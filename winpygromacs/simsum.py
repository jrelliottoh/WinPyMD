"""Rebuild the LiqMix molar property table from completed replica summaries."""
import argparse
import csv
import math
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from statistics import fmean

from .composition import MW

KEYS = {"1101": "methanol", "1102": "ethanol", "1105": "butanol",
        "1132": "octanol", "1921": "water"}
KIJ = ("kij_ch3_ch2", "kij_ch3_water", "kij_ch2_water")
HEADER = ("T_K P_MPa component1 component2 x1 H_ex_kJ/mol V_ex_cm3/mol "
          "H-Hig_kJ/mol V_cm3/mol H_GMX_kJ/mol status ns_or_ESS% seed "
          "kij_ch3_ch2 kij_ch3_water kij_ch2_water run replica notes").split()

PARAMETERS = dict(zip(KIJ, ("Kij CH3-CH2", "Kij CH3-H2O", "Kij CH2-H2O")))
PARAMETERS.update(ch3_epsilon_scale="CH3 epsilon scale", ch2_epsilon_scale="CH2 epsilon scale")


def number(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("nonfinite value")
    return result


def parse(row):
    t, p = number(row["temperature_K"]), number(row["pressure_MPa"])
    counts = {row[f"component{i}_dippr_id"]: int(row[f"component{i}_molecules"])
              for i in (1, 2) if row[f"component{i}_dippr_id"]}
    density = number(row["density_mean_kg_m3"])
    blocks = int(row["complete_1ns_blocks"])
    if not counts or min(counts.values()) <= 0 or density <= 0 or blocks < 0:
        raise ValueError("invalid counts, density or block count")
    x = {key: n / sum(counts.values()) for key, n in counts.items()}
    volume = 1000 * sum(w * MW[KEYS[key]] for key, w in x.items()) / density
    return t, p, x, number(row["enthalpy_mean_kJ_mol_molecule"]), volume, blocks


def rerun_results(root, run):
    t, p, x, h, v, blocks, name, row = run
    if len(x) != 2 or not row.get("system") or not row.get("replica"):
        return
    replica = root / name / row["system"] / f"replica-{int(row['replica']):02d}"
    mass = sum(w * MW[KEYS[key]] for key, w in x.items())
    for path in sorted(replica.glob("*/mbar_summary.csv"), key=lambda p: p.parent.name):
        if not path.parent.name.startswith(("Rerun-", "mbar-kij-", "mbar-epsilon-")):
            continue
        try:
            with path.open(encoding="utf-8-sig", newline="") as stream:
                reader = csv.DictReader(stream)
                ref = next(reader, None)
                if not ref or ref["state"] not in ("reference", "ch3-1_ch2-1"):
                    raise ValueError("missing reference state")
                for target in reader:
                    ess = number(target["effective_sample_fraction"])
                    if not 0 <= ess <= 1 + 1e-8:
                        raise ValueError("invalid effective sample fraction")
                    # Apply changes once, including for pre-anchoring density files.
                    if target.get("delta_volume_cm3_mol"):
                        dv = number(target["delta_volume_cm3_mol"])
                        dh = number(target["delta_enthalpy_kJ_mol_molecule"])
                    else:
                        dv = mass / number(target["density_g_cm3"]) - mass / number(ref["density_g_cm3"])
                        dh = number(target["enthalpy_kJ_mol_molecule"]) - number(ref["enthalpy_kJ_mol_molecule"])
                    changes = []
                    for key, label in PARAMETERS.items():
                        if key in ref and number(ref[key]) != number(target[key]):
                            changes.append(f"{label} {ref[key]} -> {target[key]}")
                    if not changes:
                        continue
                    info = dict(row, seed="rerun", notes=", ".join(changes),
                                ess=f"{ess:.2%}")
                    info.update({k: target[k] for k in KIJ if k in target})
                    source = f"{name}/{path.parent.name}"
                    yield t, p, x, h + dh, v + dv, blocks, source, info
        except (ValueError, TypeError, KeyError, ZeroDivisionError, csv.Error, OSError) as exc:
            print(f"Skipped incomplete or invalid data in {path}: {exc}")


def update(root):
    runs = []
    pure = defaultdict(list)
    gas = {}
    gas_file = root / "ideal_gas.csv"
    if gas_file.exists():
        with gas_file.open(encoding="utf-8-sig", newline="") as stream:
            for r in csv.DictReader(stream):
                gas[number(r["temperature_K"]), r["dippr_id"]] = number(r["Hig_kJ_mol"])

    for path in sorted(root.glob("LiqMix-*/replica_summary.csv")):
        try:
            with path.open(encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream):
                    t, p, x, h, v, blocks = parse(row)
                    runs.append((t, p, x, h, v, blocks, path.parent.name, row))
                    if len(x) == 1:
                        pure[t, p, next(iter(x))].append((blocks, h, v))
        except (ValueError, TypeError, KeyError, csv.Error, FileNotFoundError) as exc:
            print(f"Skipped incomplete or invalid data in {path}: {exc}")

    output = root / "SimSum.txt"
    if not runs:
        print("No readable completed LiqMix summaries. Existing table unchanged.")
        return
    reruns = [result for run in runs for result in rerun_results(root, run)]
    with tempfile.NamedTemporaryFile("w", dir=root, encoding="utf-8", newline="",
                                     delete=False) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for t, p, x, h, v, blocks, name, row in runs + reruns:
            flags = [] if blocks else ["short run"]
            if "ess" in row:
                flags.append("MBAR")
            he = ve = "NA"
            if len(x) == 1:
                he = ve = "0"
            else:
                hi = vi = 0.0
                missing = False
                for key, w in x.items():
                    refs = pure[t, p, key]
                    if not refs:
                        flags.append("missing " + KEYS[key])
                        missing = True
                        continue
                    selected = [r for r in refs if r[0]]
                    if not selected:
                        flags.append("short " + KEYS[key] + " reference")
                        selected = refs
                    hi += w * fmean(r[1] for r in selected)
                    vi += w * fmean(r[2] for r in selected)
                if not missing:
                    he, ve = f"{h-hi:.6f}", f"{v-vi:.6f}"
            residual = "NA"
            if all((t, key) in gas for key in x):
                hig = sum(w * gas[t, key] for key, w in x.items())
                residual = f"{h-hig:.6f}"
            names = [KEYS[key] for key in x]
            writer.writerow([t, p, names[0], names[1] if len(x) > 1 else "-",
                             f"{next(iter(x.values())):.8f}", he, ve, residual,
                             f"{v:.6f}", f"{h:.8f}", ", ".join(flags) or "OK",
                             row.get("ess", blocks), row.get("seed"), *(row.get(k, "NA") for k in KIJ),
                             name, row.get("replica"), row.get("notes", "")])
    Path(stream.name).replace(output)
    print(f"Updated {output} with {len(runs)} runs and {len(reruns)} rerun states.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", action="store_true", help="refresh every minute")
    args = parser.parse_args()
    try:
        while True:
            update(Path.home() / "gromacs-work")
            if not args.watch:
                break
            time.sleep(60)
    except KeyboardInterrupt:
        pass
