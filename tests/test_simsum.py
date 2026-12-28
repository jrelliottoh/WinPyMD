import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from winpygromacs.simsum import update


class SummaryTest(unittest.TestCase):
    def test_current_and_legacy_reruns_follow_production(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            run = root / "LiqMix-example"
            replica = run / "mix" / "replica-01"
            replica.mkdir(parents=True)
            (run / "replica_summary.csv").write_text(
                "system,replica,temperature_K,pressure_MPa,component1_dippr_id,"
                "component1_molecules,component2_dippr_id,component2_molecules,"
                "density_mean_kg_m3,enthalpy_mean_kJ_mol_molecule,complete_1ns_blocks,seed\n"
                "mix,1,300,1,1102,1,1921,3,1000,-36,10,12001\n")
            for name in ("Rerun-new", "mbar-kij-old", "86Rerun-hidden"):
                path = replica / name
                path.mkdir()
                (path / "mbar_summary.csv").write_text(
                    "state,kij_ch2_water,effective_sample_fraction,density_g_cm3,"
                    "enthalpy_kJ_mol_molecule,delta_volume_cm3_mol,delta_enthalpy_kJ_mol_molecule\n"
                    "reference,-0.06,1,1,-35,,\n" +
                    ("rerun,-0.07,0.944,1,-35.25,,\n" if name.startswith("mbar")
                     else "rerun,-0.08,0.5,,-36.5,-0.1,-0.5\n"))
            update(root)
            update(root)
            with (root / "SimSum.txt").open() as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual([r["seed"] for r in rows], ["12001", "rerun", "rerun"])
            self.assertEqual(rows[2]["ns_or_ESS%"], "94.40%")
            self.assertEqual(rows[2]["notes"], "Kij CH2-H2O -0.06 -> -0.07")
            self.assertEqual(float(rows[2]["H_GMX_kJ/mol"]), -36.25)
            self.assertEqual(float(rows[1]["H_GMX_kJ/mol"]), -36.5)
            self.assertAlmostEqual(float(rows[0]["V_cm3/mol"]) - float(rows[1]["V_cm3/mol"]), 0.1)

    def test_refresh(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)

            def add(name, a, b, h, blocks=10, pressure=1):
                path = root / ("LiqMix-" + name)
                path.mkdir()
                (path / "replica_summary.csv").write_text(
                    "temperature_K,pressure_MPa,component1_dippr_id,component1_molecules,"
                    "component2_dippr_id,component2_molecules,density_mean_kg_m3,"
                    "enthalpy_mean_kJ_mol_molecule,complete_1ns_blocks\n"
                    f"300,{pressure},{a},{b},1000,{h},{blocks}\n")

            def read():
                update(root)
                with (root / "SimSum.txt").open() as stream:
                    return list(csv.DictReader(stream, delimiter="\t"))

            add("1", "1101,1", "1921,3", -36)
            add("2", "1921,4", ",", -40)
            add("3", "1101,4", ",", -20, pressure=2)
            self.assertEqual(read()[0]["H_ex_kJ/mol"], "NA")
            add("4", "1101,4", ",", -24, blocks=0)
            self.assertIn("short methanol", read()[0]["status"])
            add("5", "1101,4", ",", -20)
            (root / "ideal_gas.csv").write_text(
                "temperature_K,dippr_id,Hig_kJ_mol\n300,1101,4\n300,1921,0\n")
            rows = read()
            self.assertEqual(len(rows), 5)
            self.assertEqual(float(rows[0]["H_ex_kJ/mol"]), -1)
            self.assertAlmostEqual(float(rows[0]["V_ex_cm3/mol"]), 0)
            self.assertEqual(float(rows[0]["H-Hig_kJ/mol"]), -37)
