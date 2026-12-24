"""Execute with python -m winpygromacs."""
import argparse
import csv
from .composition import MIXTURES, TEMPERATURES, WEIGHT_FRACTIONS, weight_to_mole

DEFAULT_MOLECULE_COUNT = 3000
DEFAULT_THREADS = 4

METHANOL_SMOKE_REFERENCE = """Smoke-test reference: pure methanol (DIPPR 1101),
3000 molecules, seed 12001, 298.15 K, target pressure 0.1 MPa, GROMACS 2025.4.
Measured stage averages from the 0.1/0.1/0.2 ns test:
  NVT: T=297.639 K; P=27.1425 bar; potential=-109602 kJ/mol system
  NPT: T=298.603 K; P=8.04631 bar; potential=-109176 kJ/mol system
  Production: T=298.579 K; P=0.402223 bar; potential=-109229 kJ/mol system
Production summary:
  Density=0.78319980 g/cm^3
  Enthalpy=-27.71808108 kJ/mol molecule
  Potential=-36.40976297 kJ/mol molecule
No 1 ns block standard error is available for this 0.2 ns test.
These are illustrative, not exact pass/fail targets for other runs."""

WATER_SMOKE_REFERENCE = """Smoke-test reference: pure water (DIPPR 1921, TIP4P/2005),
3000 molecules, seed 12001, 298.15 K, target pressure 0.1 MPa, GROMACS 2025.4.
Measured stage averages from the 0.1/0.1/0.2 ns test:
  NVT: T=297.402 K; P=-1738.76 bar; potential=-142289 kJ/mol system
  NPT: T=299.116 K; P=-22.8501 bar; potential=-143460 kJ/mol system
  Production: T=297.840 K; P=17.4816 bar; potential=-143499 kJ/mol system
Production summary:
  Density=0.99692988 g/cm^3
  Enthalpy=-40.40337531 kJ/mol molecule
  Potential=-47.83307499 kJ/mol molecule
No 1 ns block standard error is available for this 0.2 ns test.
These are illustrative, not exact pass/fail targets for other runs."""

MIXTURE_SMOKE_REFERENCE = """Smoke-test reference: 50 wt% methanol/water
(DIPPR 1101/1921, TraPPE-UA/TIP4P/2005), 3000 molecules, seed 12001,
298.15 K, target pressure 0.1 MPa, GROMACS 2025.4.
Realized composition: 1080 methanol + 1920 water molecules
(50.011469 wt% methanol; mole fraction 0.360000).
Measured stage averages from the 0.1/0.1/0.2 ns test:
  NVT: T=297.529 K; P=-920.378 bar; potential=-130506 kJ/mol system
  NPT: T=298.377 K; P=-28.1124 bar; potential=-133252 kJ/mol system
  Production: T=298.118 K; P=-8.11255 bar; potential=-133338 kJ/mol system
Production summary:
  Density=0.91045771 g/cm^3
  Enthalpy=-36.56255252 kJ/mol molecule
  Potential=-44.44608740 kJ/mol molecule
No 1 ns block standard error is available for this 0.2 ns test.
These are illustrative, not exact pass/fail targets for other runs."""


def _prompt_float(prompt: str, default: float) -> float:
    answer = input(prompt).strip()
    return float(answer) if answer else default


def _prompt_int(prompt: str, default: int) -> int:
    answer = input(prompt).strip()
    value = int(answer) if answer else default
    if value < 2:
        raise ValueError("Molecule count must be at least 2")
    return value


def _prompt_threads(default: int) -> int:
    answer = input(
        f"GROMACS CPU threads (not physical cores) [{default}]: "
    ).strip()
    value = int(answer) if answer else default
    if value < 1:
        raise ValueError("GROMACS CPU thread count must be at least 1")
    return value


def _prompt_run_type() -> str:
    answer = input(
        "Run type [production/test/rerun] (production): "
    ).strip().lower()
    run_type = answer or "production"
    if run_type not in ("production", "test", "rerun"):
        raise ValueError("Run type must be 'production', 'test', or 'rerun'")
    return run_type


def main():
    p = argparse.ArgumentParser(description="WinPyGromacs classroom starter")
    sub = p.add_subparsers(dest="action", required=True)
    sub.add_parser("check", help="Confirm optimized GROMACS binary via WSL")
    plan = sub.add_parser("plan", help="Generate 60-state / 12-assignment manifest")
    plan.add_argument("--out", default="assignments.csv")
    sub.add_parser("argon-test", help="Smoke-test existing argon tpr in new WSL directory")
    sub.add_parser("methanol-test", help="Build and run a short pure methanol smoke test in WSL")
    production = sub.add_parser(
        "liquid-batch",
        aliases=["liquid-production"],
        help="Run replicated NPT methanol, water, and 50 weight-percent mixture simulations",
    )
    production.add_argument(
        "--molecules",
        type=int,
        default=DEFAULT_MOLECULE_COUNT,
    )
    production.add_argument("--replicas", type=int, default=3)
    production.add_argument("--production-ns", type=float, default=10.0)
    production.add_argument("--nvt-ns", type=float, default=1.0)
    production.add_argument("--npt-ns", type=float, default=2.0)
    production.add_argument("--threads", type=int, default=DEFAULT_THREADS)
    production.add_argument(
        "--systems", nargs="+", choices=["methanol", "water", "mixture"],
        default=["methanol", "water", "mixture"],
    )
    liquid_run = sub.add_parser(
        "LiqMix",
        aliases=["liquid-run"],
        help="Run one liquid simulation selected by DIPPR IDs, composition, state point, and seed",
    )
    liquid_run.add_argument("--component1-id", type=int)
    liquid_run.add_argument("--component2-id", type=int, help="Omit for a pure fluid")
    liquid_run.add_argument(
        "--weight-percent-1",
        type=float,
        help="Mass percent of component 1 for a binary mixture",
    )
    liquid_run.add_argument(
        "--seed",
        type=int,
        help="Advanced: use this exact random seed; otherwise enter a student/replica number",
    )
    liquid_run.add_argument(
        "--temperature-k",
        type=float,
        help="Temperature in K; prompted if omitted",
    )
    liquid_run.add_argument(
        "--pressure-mpa",
        type=float,
        help="Pressure in MPa; prompted if omitted",
    )
    liquid_run.add_argument(
        "--molecules",
        type=int,
        help="Total molecule count; prompted if omitted",
    )
    liquid_run.add_argument(
        "--production-ns",
        type=float,
        help="Production time in ns; prompted if omitted",
    )
    liquid_run.add_argument(
        "--nvt-ns",
        type=float,
        help="NVT equilibration time in ns; prompted if omitted",
    )
    liquid_run.add_argument(
        "--npt-ns",
        type=float,
        help="NPT equilibration time in ns; prompted if omitted",
    )
    liquid_run.add_argument(
        "--threads",
        type=int,
        help="GROMACS CPU threads; prompts if omitted",
    )
    liquid_run.add_argument(
        "--run-dir",
        help="Absolute WSL or Windows replica directory; prompted for rerun mode if omitted",
    )
    energy = sub.add_parser("energy", help="Extract selected .edr terms")
    energy.add_argument(
        "--run-dir",
        required=True,
        help="Absolute WSL/Linux or Windows path to the run directory",
    )
    energy.add_argument("--prefix", default="smoke")
    energy.add_argument("--terms", nargs="+", required=True)
    lit = sub.add_parser("literature", help="Interpolate supplied reference data to weight fractions")
    lit.add_argument("--input", required=True)
    lit.add_argument("--out", required=True)
    lit.add_argument("--component1", required=True, choices=["methanol", "ethanol", "butanol", "octanol", "water"])
    lit.add_argument("--component2", required=True, choices=["methanol", "ethanol", "butanol", "octanol", "water"])
    a = p.parse_args()
    if a.action == "plan":
        with open(a.out, "w", newline="", encoding="utf-8") as file:
            writer = csv.writer(file)
            writer.writerow(["assignment", "mixture", "component1", "component2", "temperature_K", "w1", "x1", "pressure_bar", "status"])
            for j, (c1, c2) in enumerate(MIXTURES):
                for k, T in enumerate(TEMPERATURES):
                    assignment = j * 2 + k + 1
                    for w in WEIGHT_FRACTIONS:
                        writer.writerow([assignment, f"{c1}+{c2}", c1, c2, T, w, f"{weight_to_mole(w,c1,c2):.8f}", "TO_BE_VALIDATED", "NOT_RUN"])
        print(f"Wrote {a.out}")
    elif a.action == "literature":
        from .literature import adapt
        print(adapt(a.input, a.component1, a.component2, a.out).to_string(index=False))
    else:
        from . import wsl
        if a.action == "check":
            r = wsl.check()
        elif a.action == "argon-test":
            r = wsl.argon_test()
        elif a.action == "methanol-test":
            run_dir, _ = wsl.methanol_test()
            print("Pure methanol smoke test completed: 128 molecules, energy minimization, and 1,000 NVT steps at 300 K (2 ps).")
            print(f"Results: {run_dir}")
            return
        elif a.action in ("liquid-batch", "liquid-production"):
            from .production import run_liquid_production
            output_root = run_liquid_production(
                molecule_total=a.molecules,
                replicas=a.replicas,
                production_ns=a.production_ns,
                nvt_ns=a.nvt_ns,
                npt_ns=a.npt_ns,
                threads=a.threads,
                systems=tuple(a.systems),
            )
            print(f"Liquid simulation results (WSL): {output_root}")
            print("Review the summaries and convergence before treating values as validated.")
            return
        elif a.action in ("LiqMix", "liquid-run"):
            from .production import (
                MAX_RANDOM_SEED,
                DEFAULT_NPT_NS,
                DEFAULT_NVT_NS,
                DEFAULT_PRODUCTION_NS,
                PRESSURE_MPA,
                SMOKE_NPT_NS,
                SMOKE_NVT_NS,
                SMOKE_PRODUCTION_NS,
                SUPPORTED_COMPOUNDS,
                KijMatrix,
                TEMPERATURE_K,
                create_custom_system,
                prompt_production_kij,
                resolve_compound,
                run_custom_liquid,
                student_number_to_seed,
                validate_run_durations,
                validate_state_point,
            )

            try:
                for component_id in (a.component1_id, a.component2_id):
                    if component_id is not None:
                        resolve_compound(component_id)
                if (
                    a.nvt_ns is not None
                    and a.npt_ns is not None
                    and a.production_ns is not None
                ):
                    validate_run_durations(
                        a.nvt_ns,
                        a.npt_ns,
                        a.production_ns,
                    )
                if a.molecules is not None and a.molecules < 2:
                    raise ValueError("Molecule count must be at least 2")
                if a.threads is not None and a.threads < 1:
                    raise ValueError("GROMACS CPU thread count must be at least 1")
                run_type = _prompt_run_type()
                if run_type == "rerun":
                    run_dir = a.run_dir
                    if run_dir is None:
                        run_dir = input(
                            "Absolute path to system/replica-NN (WSL/Linux or Windows): "
                        ).strip()
                    if not run_dir:
                        raise ValueError("A completed replica directory is required")
                    run_dir = wsl.to_linux_path(run_dir)
                    from .mbar_scan import (
                        prompt_excess_reference_paths,
                        prompt_kij_matrix,
                        run_kij_mbar_rerun,
                    )

                    target_kij = prompt_kij_matrix(run_dir)
                    threads = a.threads
                    if threads is None:
                        threads = _prompt_threads(DEFAULT_THREADS)
                    pure_reference_run_dirs = prompt_excess_reference_paths(run_dir)
                    run_kij_mbar_rerun(
                        run_dir,
                        target_kij,
                        threads=threads,
                        pure_reference_run_dirs=pure_reference_run_dirs,
                    )
                    print(
                        "Review overlap and effective sample sizes before "
                        "interpreting reweighted values."
                    )
                    return

                if run_type == "test":
                    print(METHANOL_SMOKE_REFERENCE)
                    print()
                    print(WATER_SMOKE_REFERENCE)
                    print()
                    print(MIXTURE_SMOKE_REFERENCE)

                molecule_total = a.molecules
                if molecule_total is None:
                    molecule_total = _prompt_int(
                        f"Total molecule count [{DEFAULT_MOLECULE_COUNT}]: ",
                        DEFAULT_MOLECULE_COUNT,
                    )

                nvt_default = (
                    SMOKE_NVT_NS if run_type == "test" else DEFAULT_NVT_NS
                )
                npt_default = (
                    SMOKE_NPT_NS if run_type == "test" else DEFAULT_NPT_NS
                )
                production_default = (
                    SMOKE_PRODUCTION_NS
                    if run_type == "test"
                    else DEFAULT_PRODUCTION_NS
                )
                nvt_ns = a.nvt_ns
                if nvt_ns is None:
                    nvt_ns = _prompt_float(
                        f"NVT equilibration (ns) [{nvt_default:g}]: ",
                        nvt_default,
                    )
                npt_ns = a.npt_ns
                if npt_ns is None:
                    npt_ns = _prompt_float(
                        f"NPT equilibration (ns) [{npt_default:g}]: ",
                        npt_default,
                    )
                production_ns = a.production_ns
                if production_ns is None:
                    production_ns = _prompt_float(
                        f"Production (ns) [{production_default:g}]: ",
                        production_default,
                    )
                validate_run_durations(nvt_ns, npt_ns, production_ns)
                threads = a.threads
                if threads is None:
                    threads = _prompt_threads(DEFAULT_THREADS)

                supported = ", ".join(
                    f"{compound.dippr_id} ({compound.display_name})"
                    for compound in SUPPORTED_COMPOUNDS.values()
                )
                print(f"Compounds with bundled GROMACS parameters: {supported}")
                prompt_components = all(
                    value is None
                    for value in (
                        a.component1_id,
                        a.component2_id,
                        a.weight_percent_1,
                    )
                )
                component1_id = a.component1_id
                if component1_id is None:
                    component1_id = int(input("First compound DIPPR ID: ").strip())
                resolve_compound(component1_id)

                component2_id = a.component2_id
                if prompt_components:
                    second_text = input(
                        "Second compound DIPPR ID (leave blank for pure fluid): "
                    ).strip()
                    component2_id = int(second_text) if second_text else None
                if component2_id is not None:
                    resolve_compound(component2_id)

                weight_percent_1 = a.weight_percent_1
                if component2_id is not None and weight_percent_1 is None:
                    weight_percent_1 = float(
                        input("Weight percent of component 1 (0-100): ").strip()
                    )
                temperature_k = a.temperature_k
                if temperature_k is None:
                    temperature_k = _prompt_float(
                        f"Temperature (K) [{TEMPERATURE_K}]: ",
                        TEMPERATURE_K,
                    )
                pressure_mpa = a.pressure_mpa
                if pressure_mpa is None:
                    pressure_mpa = _prompt_float(
                        f"Pressure (MPa) [{PRESSURE_MPA}]: ",
                        PRESSURE_MPA,
                    )
                validate_state_point(temperature_k, pressure_mpa)
                seed = a.seed
                if seed is None:
                    student_number = int(
                        input("Student/replica number (for example, 1 or 2): ").strip()
                    )
                    seed = student_number_to_seed(student_number)
                    print(
                        f"Using generated random seed: {seed}",
                        flush=True,
                    )
                elif not 1 <= seed <= MAX_RANDOM_SEED:
                    raise ValueError(
                        f"The random seed must be from 1 to {MAX_RANDOM_SEED}"
                    )
                system = create_custom_system(
                    component1_id,
                    component2_id,
                    weight_percent_1,
                    molecule_total,
                )
                if len(system.components) > 1:
                    pure_names = " and ".join(
                        component.compound.display_name
                        for component in system.components
                    )
                    print(
                        "Warning: this LiqMix run does not include pure-component "
                        f"references for {pure_names}, so V^E/H^E will not be "
                        "calculated yet. After running both pure components, use "
                        "rerun mode to calculate excess properties.",
                        flush=True,
                    )
                    input("Press Enter to continue with the mixture run: ")
                kij = KijMatrix()
                alcohol_carbon_counts = {
                    component.compound.carbon_count
                    for component in system.components
                    if component.compound.carbon_count is not None
                }
                if len(system.components) > 1 and alcohol_carbon_counts:
                    kij = prompt_production_kij(
                        alcohol_carbon_counts,
                        has_water=system.water_count > 0,
                    )
            except ValueError as error:
                p.error(str(error))

            output_root = run_custom_liquid(
                system,
                seed=seed,
                molecule_total=molecule_total,
                production_ns=production_ns,
                nvt_ns=nvt_ns,
                npt_ns=npt_ns,
                threads=threads,
                temperature_k=temperature_k,
                pressure_mpa=pressure_mpa,
                kij=kij,
            )
            print(f"Liquid simulation results (WSL): {output_root}")
            print("Review the summary and convergence before treating values as validated.")
            return
        else:
            run_dir = wsl.to_linux_path(a.run_dir)
            r = wsl.extract_energy(run_dir, a.terms, a.prefix)
        print(r.stdout)
        print(r.stderr)


if __name__ == "__main__":
    main()
