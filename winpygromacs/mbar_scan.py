"""Reweight Lennard-Jones cross-interaction variations with MBAR."""
import csv
import io
import math
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import PurePosixPath
import numpy as np

from . import wsl
from .composition import MW
from .production import (
    CompoundSpec,
    KijMatrix,
    SUPPORTED_COMPOUNDS,
    _forcefield_with_kij,
    _parse_forcefield_parameters,
    _prompt_kij_values,
    format_kij_matrix,
    resolve_compound,
)

R_KJ_MOL_K = 0.00831446261815324
BAR_NM3_TO_KJ_MOL = 0.0602214076
DENSITY_DENOMINATOR = 602.214076


@dataclass(frozen=True)
class ParameterState:
    label: str
    kij: KijMatrix


def prompt_kij_matrix(run_dir: str) -> KijMatrix:
    _, _, compound, _, _, reference_kij = _replica_metadata(run_dir)
    if compound.carbon_count is None:
        raise ValueError("The selected reference compound is not an alcohol")
    print("Reference Kij matrix:")
    print(format_kij_matrix(reference_kij))
    candidate = _prompt_kij_values(compound.carbon_count, reference_kij)
    print("Updated Kij matrix:")
    print(format_kij_matrix(candidate))
    return candidate


def _replica_metadata(
    run_dir: str,
) -> tuple[str, dict[str, str], CompoundSpec, int, int, KijMatrix]:
    path = PurePosixPath(run_dir)
    if not path.is_absolute() or "\n" in run_dir:
        raise ValueError("--run-dir must be an absolute WSL/Linux path")
    match = re.fullmatch(r"replica-(\d+)", path.name)
    if match is None:
        raise ValueError("--run-dir must point to a system/replica-NN directory")

    system_name = path.parent.name
    replica_number = int(match.group(1))
    summary_path = str(path.parents[1] / "replica_summary.csv")
    summary = wsl.invoke("cat", summary_path).stdout
    rows = csv.DictReader(io.StringIO(summary))
    row = next(
        (
            candidate for candidate in rows
            if candidate["system"] == system_name
            and int(candidate["replica"]) == replica_number
        ),
        None,
    )
    if row is None:
        raise ValueError(
            f"No summary row for {system_name}, replica {replica_number} "
            f"in {summary_path}"
        )

    component_ids = [
        int(row[key])
        for key in ("component1_dippr_id", "component2_dippr_id")
        if row[key]
    ]
    if len(component_ids) != 2 or component_ids.count(1921) != 1:
        raise ValueError(
            "The parameter scan requires a binary alcohol/water run "
            "with water DIPPR ID 1921"
        )
    alcohol_id = next(identifier for identifier in component_ids if identifier != 1921)
    compound = SUPPORTED_COMPOUNDS.get(alcohol_id)
    if compound is None or compound.carbon_count is None:
        raise ValueError(f"Unsupported alcohol DIPPR ID for Kij rerun: {alcohol_id}")
    resolve_compound(alcohol_id)

    molecule_total = (
        int(row["component1_molecules"]) + int(row["component2_molecules"])
    )
    if component_ids[0] == 1921:
        water_count = int(row["component1_molecules"])
        alcohol_count = int(row["component2_molecules"])
    else:
        alcohol_count = int(row["component1_molecules"])
        water_count = int(row["component2_molecules"])
    if alcohol_count < 1 or water_count < 1:
        raise ValueError("The run summary must contain both water and alcohol molecules")

    temperature_k = float(row["temperature_K"])
    pressure_mpa = float(row["pressure_MPa"])
    if not math.isfinite(temperature_k) or temperature_k <= 0:
        raise ValueError("The reference temperature in replica_summary.csv is invalid")
    if not math.isfinite(pressure_mpa) or pressure_mpa <= 0:
        raise ValueError("The reference pressure in replica_summary.csv is invalid")

    def summary_kij(column: str) -> float:
        value = row.get(column, "")
        return float(value) if value else 0.0

    reference_kij = KijMatrix(
        ch3_ch2=summary_kij("kij_ch3_ch2"),
        ch3_water=summary_kij("kij_ch3_water"),
        ch2_water=summary_kij("kij_ch2_water"),
    )
    reference_kij.validate(compound.carbon_count)
    metadata = {
        "system": system_name,
        "alcohol": compound.display_name,
        "alcohol_id": str(alcohol_id),
        "temperature_K": row["temperature_K"],
        "pressure_MPa": row["pressure_MPa"],
    }
    return (
        str(path),
        metadata,
        compound,
        alcohol_count,
        water_count,
        reference_kij,
    )


def _rerun_mdp_text(mdp_text: str) -> str:
    rerun_text, replacements = re.subn(
        r"(?im)^\s*nstxout-compressed\s*=.*$",
        "nstxout-compressed = 0",
        mdp_text,
    )
    if replacements != 1:
        raise ValueError("Expected one nstxout-compressed setting in prod.mdp")
    return rerun_text


def _parse_xvg(text: str, column_count: int) -> np.ndarray:
    rows = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "@")):
            continue
        values = [float(value) for value in line.split()]
        if len(values) != column_count:
            raise ValueError(
                f"Expected {column_count} columns in GROMACS XVG data, "
                f"received {len(values)}"
            )
        rows.append(values)
    if not rows:
        raise ValueError("GROMACS produced no numeric energy data")
    values = np.asarray(rows, dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError("GROMACS XVG data contains non-finite values")
    if np.any(np.diff(values[:, 0]) < 0):
        raise ValueError("GROMACS XVG timestamps are not in chronological order")
    return values


def _extract_energy(
    run_dir: str,
    edr_path: str,
    xvg_name: str,
    terms: tuple[str, ...],
) -> np.ndarray:
    combined = None
    for term in terms:
        term_name = re.sub(r"[^A-Za-z0-9_-]+", "-", term).strip("-")
        term_xvg = f"{xvg_name.removesuffix('.xvg')}-{term_name}.xvg"
        wsl.invoke(
            wsl.GMX,
            "energy",
            "-f",
            edr_path,
            "-o",
            term_xvg,
            "-xvg",
            "none",
            cwd=run_dir,
            input_text=f"{term}\n0\n",
        )
        current = _parse_xvg(
            wsl.invoke("cat", term_xvg, cwd=run_dir).stdout,
            column_count=2,
        )
        if combined is None:
            combined = current
            continue
        if not np.allclose(combined[:, 0], current[:, 0], rtol=0.0, atol=1e-2):
            raise ValueError(f"GROMACS energy timestamps differ for term {term}")
        combined = np.column_stack((combined, current[:, 1]))
    if combined is None:
        raise ValueError("At least one GROMACS energy term is required")
    return combined


def _align_base_energy(
    target_times: np.ndarray,
    base_data: np.ndarray,
) -> np.ndarray:
    base_times = base_data[:, 0]
    indices = np.searchsorted(base_times, target_times)
    if np.any(indices >= len(base_times)):
        raise ValueError("Production energy data does not cover all rerun frames")
    if not np.allclose(base_times[indices], target_times, rtol=0.0, atol=1e-2):
        raise ValueError("Production energy times do not align with rerun trajectory frames")
    return base_data[indices, 1:]


def _analyze_mbar(
    potential_kn: np.ndarray,
    volume_n: np.ndarray,
    kinetic_n: np.ndarray,
    frame_times: np.ndarray,
    temperature_k: float,
    pressure_mpa: float,
    total_mass_g_per_mol: float,
    molecule_total: int,
    states: tuple[ParameterState, ...],
) -> tuple[list[dict[str, float | str]], np.ndarray, dict[str, float]]:
    from pymbar import MBAR, timeseries

    pressure_bar = pressure_mpa * 10.0
    beta = 1.0 / (R_KJ_MOL_K * temperature_k)
    pv_n = pressure_bar * volume_n * BAR_NM3_TO_KJ_MOL
    reduced_kn = beta * (potential_kn + pv_n[np.newaxis, :])

    equilibration_start, inefficiency, _ = timeseries.detect_equilibration(
        reduced_kn[0],
        nskip=max(1, len(volume_n) // 100),
    )
    independent_relative = timeseries.subsample_correlated_data(
        reduced_kn[0, equilibration_start:],
        g=inefficiency,
    )
    sample_indices = equilibration_start + np.asarray(independent_relative, dtype=int)
    if len(sample_indices) < 2:
        raise ValueError(
            "Too few decorrelated production frames remain for MBAR "
            f"(found {len(sample_indices)})"
        )

    selected_u_kn = reduced_kn[:, sample_indices]
    sample_counts = np.zeros(len(states), dtype=int)
    sample_counts[0] = len(sample_indices)
    estimator = MBAR(selected_u_kn, sample_counts)

    density_n = total_mass_g_per_mol / (
        DENSITY_DENOMINATOR * volume_n
    )
    enthalpy_kn = (
        potential_kn
        + kinetic_n[np.newaxis, :]
        + pv_n[np.newaxis, :]
    ) / molecule_total
    potential_per_molecule_kn = potential_kn / molecule_total

    density_results = estimator.compute_expectations(density_n[sample_indices])
    enthalpy_results = estimator.compute_expectations(
        enthalpy_kn[:, sample_indices],
        state_dependent=True,
    )
    potential_results = estimator.compute_expectations(
        potential_per_molecule_kn[:, sample_indices],
        state_dependent=True,
    )
    free_energy = estimator.compute_free_energy_differences()
    effective_samples = estimator.compute_effective_sample_number()
    overlap = estimator.compute_overlap()["matrix"]

    rows = []
    thermal_energy = R_KJ_MOL_K * temperature_k
    for index, state in enumerate(states):
        delta_free_energy = (
            thermal_energy * free_energy["Delta_f"][0, index]
        )
        delta_free_energy_se = (
            thermal_energy * free_energy["dDelta_f"][0, index]
        )
        rows.append(
            {
                "state": state.label,
                "kij_ch3_ch2": state.kij.ch3_ch2,
                "kij_ch3_water": state.kij.ch3_water,
                "kij_ch2_water": state.kij.ch2_water,
                "delta_free_energy_kJ_mol_system": delta_free_energy,
                "delta_free_energy_se_kJ_mol_system": delta_free_energy_se,
                "delta_free_energy_kJ_mol_molecule": (
                    delta_free_energy / molecule_total
                ),
                "delta_free_energy_se_kJ_mol_molecule": (
                    delta_free_energy_se / molecule_total
                ),
                "density_g_cm3": density_results["mu"][index],
                "density_se_g_cm3": density_results["sigma"][index],
                "enthalpy_kJ_mol_molecule": enthalpy_results["mu"][index],
                "enthalpy_se_kJ_mol_molecule": enthalpy_results["sigma"][index],
                "potential_kJ_mol_molecule": potential_results["mu"][index],
                "potential_se_kJ_mol_molecule": potential_results["sigma"][index],
                "effective_samples": effective_samples[index],
                "effective_sample_fraction": (
                    effective_samples[index] / len(sample_indices)
                ),
            }
        )

    diagnostics = {
        "production_frames": float(len(volume_n)),
        "equilibration_start_ps": float(frame_times[equilibration_start]),
        "statistical_inefficiency": float(inefficiency),
        "uncorrelated_frames": float(len(sample_indices)),
    }
    return rows, overlap, diagnostics


def run_kij_mbar_rerun(
    run_dir: str,
    target_kij: KijMatrix,
    *,
    threads: int = 4,
) -> str:
    if threads < 1:
        raise ValueError("threads must be at least 1")
    (
        run_dir,
        metadata,
        compound,
        alcohol_count,
        water_count,
        reference_kij,
    ) = _replica_metadata(run_dir)
    if compound.carbon_count is None:
        raise ValueError("The selected reference compound is not a parameterized alcohol")
    target_kij.validate(compound.carbon_count)
    if target_kij == reference_kij:
        raise ValueError("The entered Kij matrix matches the reference; no rerun is needed")
    states = (
        ParameterState("reference", reference_kij),
        ParameterState("rerun", target_kij),
    )
    root = PurePosixPath(run_dir)
    required_files = (
        "prod.xtc",
        "prod.edr",
        "prod.gro",
        "prod.mdp",
        "topol.top",
        "forcefield.itp",
        "alcohols.itp",
        "tip4p2005.itp",
    )
    for filename in required_files:
        wsl.invoke("test", "-f", f"{run_dir}/{filename}")

    forcefield_text = wsl.invoke("cat", f"{run_dir}/forcefield.itp").stdout
    atomtypes = _parse_forcefield_parameters(forcefield_text)
    mdp_text = _rerun_mdp_text(wsl.invoke("cat", f"{run_dir}/prod.mdp").stdout)

    analysis_dir = str(
        root
        / f"mbar-kij-{datetime.now().strftime('%Y%m%d-%H%M%S-%f')}"
    )
    wsl.invoke("mkdir", "-p", analysis_dir)
    print(f"MBAR results (WSL): {analysis_dir}", flush=True)
    print(
        f"MBAR results (Windows Explorer): {wsl.windows_path(analysis_dir)}",
        flush=True,
    )
    print(
        f"Reference: {metadata['system']}; {metadata['alcohol']}/water; "
        f"{metadata['temperature_K']} K; {metadata['pressure_MPa']} MPa",
        flush=True,
    )
    kij_tables = (
        "Reference Kij matrix:\n"
        + format_kij_matrix(reference_kij)
        + "\n\nRerun Kij matrix:\n"
        + format_kij_matrix(target_kij)
    )
    print(kij_tables, flush=True)
    wsl.invoke(
        "tee",
        f"{analysis_dir}/kij_matrices.txt",
        input_text=kij_tables + "\n",
    )
    print(
        "Re-evaluating the saved NPT trajectory at the reference and requested "
        "Kij values; this does not run new dynamics.",
        flush=True,
    )

    potential_rows = []
    reference_times = None
    for state in states:
        state_dir = f"{analysis_dir}/{state.label}"
        wsl.invoke("mkdir", "-p", state_dir)
        wsl.invoke(
            "cp",
            *(f"{run_dir}/{filename}" for filename in required_files[2:]),
            state_dir,
        )
        wsl.invoke(
            "tee",
            f"{state_dir}/forcefield.itp",
            input_text=_forcefield_with_kij(
                forcefield_text,
                atomtypes,
                compound.carbon_count,
                state.kij,
            ),
        )
        wsl.invoke(
            "tee",
            f"{state_dir}/rerun.mdp",
            input_text=mdp_text,
        )
        wsl.invoke(
            wsl.GMX,
            "grompp",
            "-f",
            "rerun.mdp",
            "-c",
            "prod.gro",
            "-p",
            "topol.top",
            "-o",
            "rerun.tpr",
            "-po",
            "rerun-mdout.mdp",
            cwd=state_dir,
        )
        print(f"Evaluating parameter state {state.label}", flush=True)
        wsl.invoke_live(
            wsl.GMX,
            "mdrun",
            "-s",
            "rerun.tpr",
            "-rerun",
            f"{run_dir}/prod.xtc",
            "-deffnm",
            "rerun",
            "-nt",
            str(threads),
            cwd=state_dir,
        )
        energy_data = _extract_energy(
            state_dir,
            "rerun.edr",
            "potential.xvg",
            ("Potential",),
        )
        if reference_times is None:
            reference_times = energy_data[:, 0]
        elif not np.allclose(reference_times, energy_data[:, 0], rtol=0.0, atol=1e-2):
            raise ValueError("Rerun energy frames differ between parameter states")
        potential_rows.append(energy_data[:, 1])

    if reference_times is None:
        raise ValueError("No reference or rerun parameter states were evaluated")
    base_data = _extract_energy(
        analysis_dir,
        f"{run_dir}/prod.edr",
        "base-properties.xvg",
        ("Volume", "Kinetic-En."),
    )
    aligned_base = _align_base_energy(reference_times, base_data)
    potential_kn = np.asarray(potential_rows, dtype=float)
    volume_n = aligned_base[:, 0]
    kinetic_n = aligned_base[:, 1]
    if np.any(volume_n <= 0):
        raise ValueError("The production trajectory contains a non-positive volume")

    total_mass_g_per_mol = (
        alcohol_count * MW[compound.key] + water_count * MW["water"]
    )
    rows, overlap, diagnostics = _analyze_mbar(
        potential_kn,
        volume_n,
        kinetic_n,
        reference_times,
        float(metadata["temperature_K"]),
        float(metadata["pressure_MPa"]),
        total_mass_g_per_mol,
        alcohol_count + water_count,
        states,
    )
    fields = list(rows[0])
    summary_text = io.StringIO()
    writer = csv.DictWriter(summary_text, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    wsl.invoke(
        "tee",
        f"{analysis_dir}/mbar_summary.csv",
        input_text=summary_text.getvalue(),
    )

    overlap_text = io.StringIO()
    overlap_writer = csv.writer(overlap_text, lineterminator="\n")
    labels = [state.label for state in states]
    overlap_writer.writerow(["state", *labels])
    for label, values in zip(labels, overlap):
        overlap_writer.writerow([label, *[f"{value:.8g}" for value in values]])
    wsl.invoke(
        "tee",
        f"{analysis_dir}/mbar_overlap.csv",
        input_text=overlap_text.getvalue(),
    )

    diagnostic_text = io.StringIO()
    diagnostic_writer = csv.writer(diagnostic_text, lineterminator="\n")
    diagnostic_writer.writerow(["diagnostic", "value"])
    for key, value in diagnostics.items():
        diagnostic_writer.writerow([key, f"{value:.8g}"])
    wsl.invoke(
        "tee",
        f"{analysis_dir}/mbar_diagnostics.csv",
        input_text=diagnostic_text.getvalue(),
    )

    for row in rows:
        print(
            f"{row['state']} (kij CH3-CH2={row['kij_ch3_ch2']:.4f}, "
            f"CH3-H2O={row['kij_ch3_water']:.4f}, "
            f"CH2-H2O={row['kij_ch2_water']:.4f}): "
            f"density={row['density_g_cm3']:.6f} g/cm^3; "
            f"enthalpy={row['enthalpy_kJ_mol_molecule']:.6f} kJ/mol molecule; "
            f"ESS={row['effective_samples']:.1f}/"
            f"{int(diagnostics['uncorrelated_frames'])} "
            f"({row['effective_sample_fraction']:.1%})",
            flush=True,
        )
    print(
        "MBAR effective sample sizes and overlap are diagnostics; states with "
        "poor overlap need additional simulations.",
        flush=True,
    )
    return analysis_dir
