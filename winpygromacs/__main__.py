"""Execute with python -m winpygromacs."""
import argparse
import csv
from .composition import MIXTURES, TEMPERATURES, WEIGHT_FRACTIONS, weight_to_mole


def main():
    p = argparse.ArgumentParser(description="WinPyGromacs classroom starter")
    sub = p.add_subparsers(dest="action", required=True)
    sub.add_parser("check", help="Confirm optimized GROMACS binary via WSL")
    plan = sub.add_parser("plan", help="Generate 60-state / 12-assignment manifest")
    plan.add_argument("--out", default="assignments.csv")
    sub.add_parser("argon-test", help="Smoke-test existing argon tpr in new WSL directory")
    energy = sub.add_parser("energy", help="Extract selected .edr terms")
    energy.add_argument("--run-dir", required=True, help="Absolute Linux path")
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
        else:
            r = wsl.extract_energy(a.run_dir, a.terms, a.prefix)
        print(r.stdout)
        print(r.stderr)


if __name__ == "__main__":
    main()
