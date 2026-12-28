"""Reweight Lennard-Jones cross-interaction variations with MBAR."""
import csv
import io
import math
import re
from dataclasses import dataclass
from datetime import datetime
from decimal import Decimal
from pathlib import Path, PurePosixPath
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
    _, metadata, components, _, reference_kij = _replica_metadata(run_dir)
    carbon_counts = {
        component.carbon_count
        for component in components
        if component.carbon_count is not None
    }
    has_water = any(component.key == "water" for component in components)
    print("Reference Kij matrix:")
    print(format_kij_matrix(reference_kij))
    mixture_label = metadata.get("components") or " + ".join(
        component.display_name for component in components
    )
    print(f"Mixture: {mixture_label}")
    candidate = _prompt_kij_values(
        carbon_counts,
        reference_kij,
        has_water=has_water,
    )
    print("Updated Kij matrix:")
    print(format_kij_matrix(candidate))
    return candidate


def _trajectory_files(has_water):
    required_files = [
        "prod.xtc",
        "prod.edr",
        "prod.gro",
        "prod.mdp",
        "topol.top",
        "forcefield.itp",
        "alcohols.itp",
    ]
    if has_water:
        required_files.append("tip4p2005.itp")
    return required_files


def _saved_runs():
    linux = PurePosixPath(wsl.home_directory()) / "gromacs-work"
    root = Path(wsl.windows_path(str(linux)))
    for summary in sorted(root.glob("LiqMix-*/replica_summary.csv"), reverse=True):
        try:
            with summary.open(encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream):
                    ids = tuple(int(row[k]) for k in
                                ("component1_dippr_id", "component2_dippr_id") if row[k])
                    folder = summary.parent / row["system"] / f"replica-{int(row['replica']):02d}"
                    if not folder.is_dir():
                        continue
                    if len(ids) == 2:
                        if not all((folder / f).is_file() for f in _trajectory_files(1921 in ids)):
                            continue
                    elif not (summary.parent / "system_summary.csv").is_file():
                        continue
                    if len(ids) == 2:
                        weight = float(row["weight_percent_component1"])
                        if not 0 <= weight <= 100:
                            continue
                    t, p = float(row["temperature_K"]), float(row["pressure_MPa"])
                    path = linux / folder.relative_to(root).as_posix()
                    yield ids, t, p, row, str(path)
        except (OSError, csv.Error, ValueError, KeyError, TypeError) as exc:
            print(f"Skipping unreadable summary {summary.parent.name}: {exc}")


def _choice_index(count):
    if not count:
        print("No matching completed runs found in ~/gromacs-work.")
    prompt = "Choice number [1] (or P for a replica path): " if count else "Enter P for a replica path: "
    while True:
        answer = input(prompt).strip()
        if count and not answer:
            return 0
        if answer.lower() == "p":
            return None
        if answer.isdecimal() and 1 <= int(answer) <= count:
            return int(answer) - 1
        if count:
            print("Enter a listed number or P.")


def _choose_run(label, choices):
    print(f"Available {label} runs:")
    for i, (ids, t, p, row, path) in enumerate(choices, 1):
        source = PurePosixPath(path)
        detail = ""
        if len(ids) == 2:
            kij = ", ".join(row.get(k) or "0" for k in
                            ("kij_ch3_ch2", "kij_ch3_water", "kij_ch2_water"))
            detail = (f"{row.get('weight_percent_component1', '?')} wt% "
                      f"{resolve_compound(ids[0]).display_name}, Kij ({kij}), ")
        print(f"  {i}. {t:g} K, {p:g} MPa, {detail}"
              f"{row.get('complete_1ns_blocks', '?')} complete 1 ns blocks, "
              f"seed {row.get('seed', '?')} [{source.parent.parent.name}/{source.name}]")
    index = _choice_index(len(choices))
    if index is None:
        return wsl.to_linux_path(input("Replica directory: ").strip())
    return choices[index][-1]


def prompt_saved_mixture(first=None, second=None):
    print("Supported compounds:", ", ".join(
        f"{c.dippr_id} ({c.display_name})" for c in SUPPORTED_COMPOUNDS.values()))
    first = first or int(input("First compound DIPPR ID: ").strip())
    second = second or int(input("Second compound DIPPR ID: ").strip())
    names = [resolve_compound(i).display_name for i in (first, second)]
    if first == second:
        raise ValueError("A rerun requires two different compounds")
    groups = {}
    for run in _saved_runs():
        ids, t, p, row, _ = run
        if set(ids) != {first, second}:
            continue
        weight = Decimal(row["weight_percent_component1"])
        if ids[0] != first:
            weight = 100 - weight
        groups.setdefault((weight, t, p), []).append(run)

    conditions = sorted(groups)
    print(f"Available conditions for {names[0]} + {names[1]}")
    if conditions:
        print(f"  #  {names[0]} wt% | {names[1]} wt% | T (K) | P (MPa) | Runs")
    for i, (weight, t, p) in enumerate(conditions, 1):
        print(f"  {i}. {weight:.6f} | {100-weight:.6f} | {t:.10g} | {p:.10g} | "
              f"{len(groups[weight, t, p])}")
    index = _choice_index(len(conditions))
    if index is None:
        return wsl.to_linux_path(input("Replica directory: ").strip())
    matches = groups[conditions[index]]
    if len(matches) == 1:
        return matches[0][-1]
    return _choose_run(" + ".join(names), matches)


def prompt_excess_reference_paths(run_dir: str) -> tuple[str, str]:
    _, metadata, components, _, _ = _replica_metadata(run_dir)
    t = float(metadata["temperature_K"])
    p = float(metadata["pressure_MPa"])
    saved = list(_saved_runs())
    paths = []
    for component in components:
        choices = [
            run for run in saved if run[0] == (component.dippr_id,)
            and math.isclose(run[1], t, rel_tol=0, abs_tol=1e-6)
            and math.isclose(run[2], p, rel_tol=0, abs_tol=1e-8)
        ]
        # Keep newest first for ties, but prefer longer production references.
        choices.sort(key=lambda run: int(run[3].get("complete_1ns_blocks") or 0),
                     reverse=True)
        paths.append(_choose_run(f"pure {component.display_name} at {t:g} K, {p:g} MPa", choices))
    return paths[0], paths[1]


def _read_replica_summary_row(
    run_dir: str,
) -> tuple[str, str, dict[str, str], str]:
    path = PurePosixPath(run_dir)
    if not path.is_absolute() or "\n" in run_dir:
        raise ValueError("--run-dir must be an absolute WSL/Linux path")
    match = re.fullmatch(r"replica-(\d+)", path.name)
    if match is None:
        raise ValueError("--run-dir must point to a system/replica-NN directory")

    system_name = path.parent.name
    replica_number = int(match.group(1))
    output_root = str(path.parents[1])
    summary_path = f"{output_root}/replica_summary.csv"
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
    return str(path), system_name, row, output_root


def _replica_metadata(
    run_dir: str,
) -> tuple[str, dict[str, str], tuple[CompoundSpec, ...], tuple[int, ...], KijMatrix]:
    path, system_name, row, _ = _read_replica_summary_row(run_dir)
    component_ids = [
        int(row[key])
        for key in ("component1_dippr_id", "component2_dippr_id")
        if row[key]
    ]
    if len(component_ids) != 2:
        raise ValueError(
            "The parameter scan requires a binary mixture with at least one "
            "configured alcohol"
        )
    components = tuple(SUPPORTED_COMPOUNDS.get(identifier) for identifier in component_ids)
    if any(component is None for component in components):
        raise ValueError("The run summary contains an unsupported component ID")
    resolved_components = tuple(
        resolve_compound(component.dippr_id)
        for component in components
        if component is not None
    )
    carbon_counts = {
        component.carbon_count
        for component in resolved_components
        if component.carbon_count is not None
    }
    if not carbon_counts:
        raise ValueError(
            "The parameter scan requires a binary mixture containing an alcohol"
        )
    component_counts = tuple(
        int(row[key])
        for key in ("component1_molecules", "component2_molecules")
    )
    if any(count < 1 for count in component_counts):
        raise ValueError("The run summary must contain both mixture components")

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
    reference_kij.validate(
        None if any(count > 1 for count in carbon_counts) else 1
    )
    metadata = {
        "system": system_name,
        "components": " + ".join(
            component.display_name for component in resolved_components
        ),
        "temperature_K": row["temperature_K"],
        "pressure_MPa": row["pressure_MPa"],
    }
    return (
        str(path),
        metadata,
        resolved_components,
        component_counts,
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


def _pure_component_reference(
    run_dir: str,
    expected_compound: CompoundSpec,
    temperature_k: float,
    pressure_mpa: float,
) -> dict[str, float | None]:
    _, system_name, replica_row, output_root = _read_replica_summary_row(run_dir)
    component_ids = [
        int(replica_row[key])
        for key in ("component1_dippr_id", "component2_dippr_id")
        if replica_row[key]
    ]
    if component_ids != [expected_compound.dippr_id]:
        raise ValueError(
            f"Reference path must be a pure {expected_compound.display_name} run"
        )

    summary_path = f"{output_root}/system_summary.csv"
    summary_rows = csv.DictReader(
        io.StringIO(wsl.invoke("cat", summary_path).stdout)
    )
    summary_row = next(
        (row for row in summary_rows if row["system"] == system_name),
        None,
    )
    if summary_row is None:
        raise ValueError(f"No system summary row for {system_name} in {summary_path}")

    for label, row in (("replica", replica_row), ("system", summary_row)):
        if not math.isclose(
            float(row["temperature_K"]),
            temperature_k,
            rel_tol=0.0,
            abs_tol=1e-6,
        ):
            raise ValueError(
                f"The pure {expected_compound.display_name} {label} temperature "
                "does not match the mixture"
            )
        if not math.isclose(
            float(row["pressure_MPa"]),
            pressure_mpa,
            rel_tol=0.0,
            abs_tol=1e-8,
        ):
            raise ValueError(
                f"The pure {expected_compound.display_name} {label} pressure "
                "does not match the mixture"
            )

    def optional_float(row: dict[str, str], key: str) -> float | None:
        value = row.get(key, "")
        return float(value) if value else None

    density = float(summary_row["mean_density_g_cm3"])
    enthalpy = float(summary_row["mean_enthalpy_kJ_mol_molecule"])
    if not math.isfinite(density) or density <= 0 or not math.isfinite(enthalpy):
        raise ValueError(
            f"The pure {expected_compound.display_name} reference summary "
            "contains an invalid density or enthalpy"
        )
    return {
        "density_g_cm3": density,
        "density_se_g_cm3": optional_float(
            summary_row,
            "density_1ns_block_se_g_cm3",
        ),
        "enthalpy_kJ_mol_molecule": enthalpy,
        "enthalpy_se_kJ_mol_molecule": optional_float(
            summary_row,
            "enthalpy_1ns_block_se",
        ),
    }


def _calculate_excess_properties(
    *,
    mole_fraction_1: float,
    molecular_weight_1: float,
    molecular_weight_2: float,
    mixture_density: float,
    mixture_density_se: float | None,
    mixture_enthalpy: float,
    mixture_enthalpy_se: float | None,
    pure_1: dict[str, float | None],
    pure_2: dict[str, float | None],
) -> dict[str, float | None]:
    mole_fraction_2 = 1.0 - mole_fraction_1
    molar_mass_mix = (
        mole_fraction_1 * molecular_weight_1
        + mole_fraction_2 * molecular_weight_2
    )
    density_1 = float(pure_1["density_g_cm3"])
    density_2 = float(pure_2["density_g_cm3"])
    enthalpy_1 = float(pure_1["enthalpy_kJ_mol_molecule"])
    enthalpy_2 = float(pure_2["enthalpy_kJ_mol_molecule"])
    excess_volume = (
        molar_mass_mix / mixture_density
        - mole_fraction_1 * molecular_weight_1 / density_1
        - mole_fraction_2 * molecular_weight_2 / density_2
    )
    excess_enthalpy = (
        mixture_enthalpy
        - mole_fraction_1 * enthalpy_1
        - mole_fraction_2 * enthalpy_2
    )

    pure_1_density_se = pure_1["density_se_g_cm3"]
    pure_2_density_se = pure_2["density_se_g_cm3"]
    volume_se = None
    if all(
        value is not None
        for value in (mixture_density_se, pure_1_density_se, pure_2_density_se)
    ):
        volume_se = math.sqrt(
            (
                molar_mass_mix
                / mixture_density**2
                * float(mixture_density_se)
            )
            ** 2
            + (
                mole_fraction_1
                * molecular_weight_1
                / density_1**2
                * float(pure_1_density_se)
            )
            ** 2
            + (
                mole_fraction_2
                * molecular_weight_2
                / density_2**2
                * float(pure_2_density_se)
            )
            ** 2
        )

    pure_1_enthalpy_se = pure_1["enthalpy_se_kJ_mol_molecule"]
    pure_2_enthalpy_se = pure_2["enthalpy_se_kJ_mol_molecule"]
    enthalpy_se = None
    if all(
        value is not None
        for value in (
            mixture_enthalpy_se,
            pure_1_enthalpy_se,
            pure_2_enthalpy_se,
        )
    ):
        enthalpy_se = math.sqrt(
            float(mixture_enthalpy_se) ** 2
            + (mole_fraction_1 * float(pure_1_enthalpy_se)) ** 2
            + (mole_fraction_2 * float(pure_2_enthalpy_se)) ** 2
        )
    return {
        "excess_molar_volume_cm3_mol": excess_volume,
        "excess_molar_volume_se_cm3_mol": volume_se,
        "excess_molar_enthalpy_kJ_mol": excess_enthalpy,
        "excess_molar_enthalpy_se_kJ_mol": enthalpy_se,
    }


def _write_mixture_excess(
    analysis_dir: str,
    mixture_metadata: dict[str, str],
    mixture_components: tuple[CompoundSpec, ...],
    mixture_counts: tuple[int, ...],
    mixture_row: dict[str, str],
    result: dict[str, float],
    pure_references: tuple[dict[str, float | None], dict[str, float | None]],
    target_kij: KijMatrix,
) -> None:
    total_molecules = sum(mixture_counts)
    x1 = mixture_counts[0] / total_molecules
    component1, component2 = mixture_components
    pure_1, pure_2 = pure_references
    row: dict[str, object] = {
        "component1_dippr_id": component1.dippr_id,
        "component1_name": component1.display_name,
        "component2_dippr_id": component2.dippr_id,
        "component2_name": component2.display_name,
        "component1_mole_fraction": f"{x1:.8f}",
        "component1_weight_fraction": (
            f"{float(mixture_row['weight_percent_component1']) / 100.0:.8f}"
        ),
        "temperature_K": mixture_metadata["temperature_K"],
        "pressure_MPa": mixture_metadata["pressure_MPa"],
        "kij_ch3_ch2": f"{target_kij.ch3_ch2:.6f}",
        "kij_ch3_water": f"{target_kij.ch3_water:.6f}",
        "kij_ch2_water": f"{target_kij.ch2_water:.6f}",
        "component1_pure_density_g_cm3": f"{float(pure_1['density_g_cm3']):.8f}",
        "component2_pure_density_g_cm3": f"{float(pure_2['density_g_cm3']):.8f}",
        "component1_pure_enthalpy_kJ_mol_molecule": (
            f"{float(pure_1['enthalpy_kJ_mol_molecule']):.8f}"
        ),
        "component2_pure_enthalpy_kJ_mol_molecule": (
            f"{float(pure_2['enthalpy_kJ_mol_molecule']):.8f}"
        ),
    }
    row.update(
        {
            key: f"{value:.8f}" if value is not None else ""
            for key, value in result.items()
        }
    )
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=list(row))
    writer.writeheader()
    writer.writerow(row)
    wsl.invoke(
        "tee",
        f"{analysis_dir}/mixture_excess.csv",
        input_text=output.getvalue(),
    )
    print(
        f"Excess molar volume: {result['excess_molar_volume_cm3_mol']:.6f} "
        "cm^3/mol; excess molar enthalpy: "
        f"{result['excess_molar_enthalpy_kJ_mol']:.6f} kJ/mol",
        flush=True,
    )


def _anchor_production(rows, production, molar_mass):
    """Apply paired MBAR changes to the selected replica's full production means."""
    rho = float(production["density_mean_kg_m3"]) / 1000
    means = {
        "enthalpy": float(production["enthalpy_mean_kJ_mol_molecule"]),
        "potential": float(production["potential_mean_kJ_mol_molecule"]),
    }
    reference = rows[0].copy()
    for row in rows:
        for prop, unit in (("density", "g_cm3"), ("enthalpy", "kJ_mol_molecule"),
                           ("potential", "kJ_mol_molecule")):
            key = f"{prop}_{unit}"
            se = f"{prop}_se_{unit}"
            row["raw_mbar_" + key] = row[key]
            row["raw_mbar_" + se] = row[se]
            # The paired change and production mean share frames.
            row[se] = ""
            if prop == "density":
                dv = molar_mass / row[key] - molar_mass / reference[key]
                volume = molar_mass / rho + dv
                if not math.isfinite(volume) or volume <= 0:
                    raise ValueError("Invalid anchored molar volume")
                row["delta_volume_cm3_mol"] = dv
                row["volume_cm3_mol"] = volume
                row[key] = molar_mass / volume
            else:
                delta = row[key] - reference[key]
                row[f"delta_{key}"] = delta
                row[key] = means[prop] + delta


def _summary_row(row):
    """Use SimSum's molar volume column while retaining raw MBAR diagnostics."""
    summary = {}
    for key, value in row.items():
        if key == "density_g_cm3":
            summary["V_cm3/mol"] = f"{row['volume_cm3_mol']:.6f}"
        elif key not in ("density_se_g_cm3", "volume_cm3_mol"):
            summary[key] = value
    return summary


def run_kij_mbar_rerun(
    run_dir: str,
    target_kij: KijMatrix,
    *,
    threads: int = 4,
    pure_reference_run_dirs: tuple[str, str] | None = None,
) -> str:
    if threads < 1:
        raise ValueError("threads must be at least 1")
    (
        run_dir,
        metadata,
        components,
        component_counts,
        reference_kij,
    ) = _replica_metadata(run_dir)
    carbon_counts = {
        component.carbon_count
        for component in components
        if component.carbon_count is not None
    }
    has_water = any(component.key == "water" for component in components)
    has_ch2_sites = any(count > 1 for count in carbon_counts)
    target_kij.validate(None if has_ch2_sites else 1)
    if target_kij == reference_kij:
        raise ValueError("The entered Kij matrix matches the reference; no rerun is needed")
    _, _, mixture_row, _ = _read_replica_summary_row(run_dir)
    if pure_reference_run_dirs is None:
        pure_references = None
        print(
            "Pure-component references were not provided; mixture excess "
            "properties will not be calculated.",
            flush=True,
        )
    else:
        if len(pure_reference_run_dirs) != 2:
            raise ValueError("Exactly two pure-component reference run paths are required")
        pure_references = tuple(
            _pure_component_reference(
                reference_dir,
                component,
                float(metadata["temperature_K"]),
                float(metadata["pressure_MPa"]),
            )
            for component, reference_dir in zip(components, pure_reference_run_dirs)
        )
    states = (
        ParameterState("reference", reference_kij),
        ParameterState("rerun", target_kij),
    )
    root = PurePosixPath(run_dir)
    required_files = _trajectory_files(has_water)
    for filename in required_files:
        wsl.invoke("test", "-f", f"{run_dir}/{filename}")

    forcefield_text = wsl.invoke("cat", f"{run_dir}/forcefield.itp").stdout
    atomtypes = _parse_forcefield_parameters(forcefield_text)
    mdp_text = _rerun_mdp_text(wsl.invoke("cat", f"{run_dir}/prod.mdp").stdout)

    analysis_dir = str(
        root
        / f"Rerun-{datetime.now().strftime('%Y%m%d-%H%M%S-%f')}"
    )
    wsl.invoke("mkdir", "-p", analysis_dir)
    print(f"MBAR results (WSL): {analysis_dir}", flush=True)
    print(
        f"MBAR results (Windows Explorer): {wsl.windows_path(analysis_dir)}",
        flush=True,
    )
    print(
        f"Reference: {metadata['system']}; {metadata['components']}; "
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
                carbon_counts,
                state.kij,
                has_water=has_water,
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

    total_mass_g_per_mol = sum(
        count * MW[component.key]
        for component, count in zip(components, component_counts)
    )
    rows, overlap, diagnostics = _analyze_mbar(
        potential_kn,
        volume_n,
        kinetic_n,
        reference_times,
        float(metadata["temperature_K"]),
        float(metadata["pressure_MPa"]),
        total_mass_g_per_mol,
        sum(component_counts),
        states,
    )
    _anchor_production(rows, mixture_row, total_mass_g_per_mol / sum(component_counts))
    print("Enthalpy, potential and molar volume use production means plus MBAR changes.")
    summary_rows = [_summary_row(row) for row in rows]
    fields = list(summary_rows[0])
    summary_text = io.StringIO()
    writer = csv.DictWriter(summary_text, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(summary_rows)
    wsl.invoke(
        "tee",
        f"{analysis_dir}/mbar_summary.csv",
        input_text=summary_text.getvalue(),
    )
    if pure_references is not None:
        target_row = rows[1]
        excess = _calculate_excess_properties(
            mole_fraction_1=component_counts[0] / sum(component_counts),
            molecular_weight_1=MW[components[0].key],
            molecular_weight_2=MW[components[1].key],
            mixture_density=float(target_row["density_g_cm3"]),
            mixture_density_se=None,
            mixture_enthalpy=float(target_row["enthalpy_kJ_mol_molecule"]),
            mixture_enthalpy_se=None,
            pure_1=pure_references[0],
            pure_2=pure_references[1],
        )
        _write_mixture_excess(
            analysis_dir,
            metadata,
            components,
            component_counts,
            mixture_row,
            excess,
            pure_references,
            target_kij,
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
            f"V={row['volume_cm3_mol']:.6f} cm^3/mol; "
            f"delta V={row['delta_volume_cm3_mol']:+.6f} cm^3/mol; "
            f"enthalpy={row['enthalpy_kJ_mol_molecule']:.6f} kJ/mol; "
            f"delta H={row['delta_enthalpy_kJ_mol_molecule']:+.6f} kJ/mol; "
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
