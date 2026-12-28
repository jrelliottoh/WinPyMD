import math
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from winpygromacs.mbar_scan import (
    KijMatrix,
    ParameterState,
    _analyze_mbar,
    _anchor_production,
    _choice_index,
    _saved_runs,
    _summary_row,
    _calculate_excess_properties,
    _forcefield_with_kij,
    _parse_forcefield_parameters,
    _rerun_mdp_text,
    format_kij_matrix,
    prompt_kij_matrix,
)
from winpygromacs.production import SUPPORTED_COMPOUNDS


FORCEFIELD = (
    Path(__file__).resolve().parents[1]
    / "forcefields"
    / "trappeua_tip4p2005"
    / "forcefield.itp"
).read_text(encoding="utf-8")


class SavedRunTests(unittest.TestCase):
    def test_enter_defaults_to_first_only_when_choices_exist(self):
        with patch("builtins.input", side_effect=["", "", "p"]), redirect_stdout(StringIO()):
            self.assertEqual(_choice_index(3), 0)
            self.assertIsNone(_choice_index(0))

    def test_archive_and_restore_by_folder_prefix(self):
        with (
            TemporaryDirectory() as root,
            patch("winpygromacs.wsl.home_directory", return_value="/home/student"),
            patch("winpygromacs.wsl.windows_path", return_value=root),
        ):
            active = Path(root) / "LiqMix-example"
            archived = Path(root) / "86LiqMix-example"
            (active / "water" / "replica-01").mkdir(parents=True)
            (active / "system_summary.csv").touch()
            (active / "replica_summary.csv").write_text(
                "system,replica,component1_dippr_id,component2_dippr_id,temperature_K,pressure_MPa\n"
                "water,1,1921,,298.15,0.1\n"
            )
            original = list(_saved_runs())
            self.assertEqual(len(original), 1)
            active.rename(archived)
            self.assertEqual(list(_saved_runs()), [])
            archived.rename(active)
            self.assertEqual(list(_saved_runs()), original)


class KijMatrixTests(unittest.TestCase):
    def test_matrix_format_is_symmetric_with_zero_diagonal(self):
        table = format_kij_matrix(KijMatrix(0.01, 0.03, 0.04))
        lines = table.splitlines()

        self.assertIn("CH3      CH2      H2O", lines[0])
        self.assertEqual(lines[1].split(), ["CH3", "0.0000", "0.0100", "0.0300"])
        self.assertEqual(lines[2].split(), ["CH2", "0.0100", "0.0000", "0.0400"])
        self.assertEqual(lines[3].split(), ["H2O", "0.0300", "0.0400", "0.0000"])

    def test_invalid_kij_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "less than 1.0"):
            KijMatrix(1.0, 0.0, 0.0).validate(2)
        with self.assertRaisesRegex(ValueError, "less than 1.0"):
            KijMatrix(float("nan"), 0.0, 0.0).validate(2)
        with self.assertRaisesRegex(ValueError, "no CH2 sites"):
            KijMatrix(0.01, 0.0, 0.04).validate(1)

    def test_forcefield_applies_kij_to_all_ethanol_unlike_pairs(self):
        atomtypes = _parse_forcefield_parameters(FORCEFIELD)
        kij = KijMatrix(0.01, 0.03, 0.04)
        forcefield = _forcefield_with_kij(
            FORCEFIELD,
            atomtypes,
            carbon_count=2,
            kij=kij,
        )
        lines = forcefield.splitlines()
        start = lines.index("[ nonbond_params ]")
        entries = [
            line.split()
            for line in lines[start + 2:]
            if line.split()[:1] and line.split()[0].startswith(("CH3_", "CH2_"))
        ]
        pairs = {(entry[0], entry[1]): entry for entry in entries}
        self.assertEqual(
            set(pairs),
            {
                ("CH3_C", "CH2_O"),
                ("CH3_C", "T4P_OW"),
                ("CH2_O", "T4P_OW"),
            },
        )

        expected = (
            ("CH3_C", "CH2_O", kij.ch3_ch2),
            ("CH3_C", "T4P_OW", kij.ch3_water),
            ("CH2_O", "T4P_OW", kij.ch2_water),
        )
        for left_type, right_type, kij_value in expected:
            left_sigma, left_epsilon = atomtypes[left_type]
            right_sigma, right_epsilon = atomtypes[right_type]
            entry = pairs[(left_type, right_type)]
            self.assertAlmostEqual(
                float(entry[3]),
                (left_sigma + right_sigma) / 2,
            )
            self.assertAlmostEqual(
                float(entry[4]),
                math.sqrt(left_epsilon * right_epsilon) * (1 - kij_value),
            )

    def test_methanol_only_overrides_ch3_water(self):
        atomtypes = _parse_forcefield_parameters(FORCEFIELD)
        forcefield = _forcefield_with_kij(
            FORCEFIELD,
            atomtypes,
            carbon_count=1,
            kij=KijMatrix(ch3_water=0.03),
        )
        overrides = forcefield.split("[ nonbond_params ]", 1)[1]
        entries = [line.split() for line in overrides.splitlines() if line.startswith("CH")]
        self.assertEqual(
            [(entry[0], entry[1]) for entry in entries],
            [("CH3_O", "T4P_OW")],
        )

    def test_forcefield_applies_ch3_ch2_kij_across_methanol_and_octanol_sites(self):
        atomtypes = _parse_forcefield_parameters(FORCEFIELD)
        forcefield = _forcefield_with_kij(
            FORCEFIELD,
            atomtypes,
            carbon_count={1, 8},
            kij=KijMatrix(ch3_ch2=0.05),
            has_water=False,
        )
        entries = [
            line.split()
            for line in forcefield.split("[ nonbond_params ]", 1)[1].splitlines()
            if line.startswith("CH")
        ]

        self.assertEqual(
            {(entry[0], entry[1]) for entry in entries},
            {
                ("CH3_O", "CH2_C"),
                ("CH3_O", "CH2_O"),
                ("CH3_C", "CH2_C"),
                ("CH3_C", "CH2_O"),
            },
        )

    def test_forcefield_can_replace_its_generated_reference_kij(self):
        atomtypes = _parse_forcefield_parameters(FORCEFIELD)
        reference = _forcefield_with_kij(
            FORCEFIELD,
            atomtypes,
            carbon_count=1,
            kij=KijMatrix(ch3_water=-0.05),
        )
        target = _forcefield_with_kij(
            reference,
            atomtypes,
            carbon_count=1,
            kij=KijMatrix(ch3_water=-0.073),
        )

        self.assertEqual(target.count("[ nonbond_params ]"), 1)
        overrides = target.split("[ nonbond_params ]", 1)[1]
        entry = next(
            line.split()
            for line in overrides.splitlines()
            if line.startswith("CH3_O")
        )
        expected_epsilon = (
            math.sqrt(atomtypes["CH3_O"][1] * atomtypes["T4P_OW"][1])
            * 1.073
        )
        self.assertEqual(entry[:2], ["CH3_O", "T4P_OW"])
        self.assertAlmostEqual(float(entry[4]), expected_epsilon)

    def test_existing_nonbond_parameter_overrides_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "unmanaged"):
            _forcefield_with_kij(
                "[ nonbond_params ]\n[ atomtypes ]\n",
                _parse_forcefield_parameters(FORCEFIELD),
                carbon_count=1,
                kij=KijMatrix(),
            )

    def test_rerun_mdp_disables_compressed_coordinate_output(self):
        mdp = "integrator = md\nnstxout-compressed = 5000\n"
        self.assertEqual(
            _rerun_mdp_text(mdp),
            "integrator = md\nnstxout-compressed = 0\n",
        )

    def test_prompt_displays_reference_and_returns_updated_symmetric_matrix(self):
        reference = KijMatrix(0.0, 0.0, 0.0)
        metadata = (
            "/home/student/run/system/replica-01",
            {},
            (SUPPORTED_COMPOUNDS[1102], SUPPORTED_COMPOUNDS[1921]),
            (100, 100),
            reference,
        )
        output = StringIO()
        with (
            patch("winpygromacs.mbar_scan._replica_metadata", return_value=metadata),
            patch("builtins.input", side_effect=["0.01", "0.03", "0.04"]),
            redirect_stdout(output),
        ):
            result = prompt_kij_matrix(metadata[0])

        self.assertEqual(result, KijMatrix(0.01, 0.03, 0.04))
        self.assertIn("Reference Kij matrix:", output.getvalue())
        self.assertIn("Updated Kij matrix:", output.getvalue())
        self.assertIn("0.0100", output.getvalue())
        self.assertIn("0.0400", output.getvalue())

    def test_prompt_for_methanol_only_requests_ch3_water_kij(self):
        metadata = (
            "/home/student/run/system/replica-01",
            {},
            (SUPPORTED_COMPOUNDS[1101], SUPPORTED_COMPOUNDS[1921]),
            (100, 100),
            KijMatrix(),
        )
        output = StringIO()
        with (
            patch("winpygromacs.mbar_scan._replica_metadata", return_value=metadata),
            patch("builtins.input", return_value="-0.02") as user_input,
            redirect_stdout(output),
        ):
            result = prompt_kij_matrix(metadata[0])

        self.assertEqual(result, KijMatrix(ch3_water=-0.02))
        user_input.assert_called_once_with("kij(CH3,H2O) [0]: ")
        self.assertIn("enter only kij(CH3,H2O)", output.getvalue())

    def test_prompt_for_alcohol_mixture_without_water_only_requests_ch3_ch2(self):
        metadata = (
            "/home/student/run/system/replica-01",
            {},
            (SUPPORTED_COMPOUNDS[1101], SUPPORTED_COMPOUNDS[1105]),
            (100, 100),
            KijMatrix(),
        )
        with (
            patch("winpygromacs.mbar_scan._replica_metadata", return_value=metadata),
            patch("builtins.input", return_value="-0.02") as user_input,
            redirect_stdout(StringIO()),
        ):
            result = prompt_kij_matrix(metadata[0])

        self.assertEqual(result, KijMatrix(ch3_ch2=-0.02))
        user_input.assert_called_once_with("kij(CH3,CH2) [0]: ")

    def test_production_anchor_preserves_energy_and_volume_changes(self):
        production = {"density_mean_kg_m3": "800",
                      "enthalpy_mean_kJ_mol_molecule": "-36.74484708",
                      "potential_mean_kJ_mol_molecule": "-45"}
        ref = dict(density_g_cm3=1.0, density_se_g_cm3=0.001,
                   enthalpy_kJ_mol_molecule=-36.732919, enthalpy_se_kJ_mol_molecule=0.006,
                   potential_kJ_mol_molecule=-44, potential_se_kJ_mol_molecule=0.005)
        target = dict(ref, density_g_cm3=1.25, enthalpy_kJ_mol_molecule=-36.747637,
                      potential_kJ_mol_molecule=-44.1)
        _anchor_production([ref, target], production, 20)
        self.assertAlmostEqual(ref["enthalpy_kJ_mol_molecule"], -36.74484708)
        self.assertAlmostEqual(target["enthalpy_kJ_mol_molecule"], -36.75956508)
        self.assertAlmostEqual(target["potential_kJ_mol_molecule"], -45.1)
        self.assertAlmostEqual(ref["volume_cm3_mol"], 25)
        self.assertAlmostEqual(target["volume_cm3_mol"], 21)
        self.assertAlmostEqual(target["density_g_cm3"], 20 / 21)
        self.assertEqual(target["raw_mbar_density_g_cm3"], 1.25)
        self.assertEqual(target["density_se_g_cm3"], "")
        summary = _summary_row(target)
        self.assertEqual(summary["V_cm3/mol"], "21.000000")
        self.assertNotIn("density_g_cm3", summary)
        self.assertNotIn("volume_cm3_mol", summary)
        self.assertEqual(summary["raw_mbar_density_g_cm3"], 1.25)

    def test_excess_properties_use_mole_fraction_and_independent_errors(self):
        result = _calculate_excess_properties(
            mole_fraction_1=0.4,
            molecular_weight_1=32.0,
            molecular_weight_2=74.0,
            mixture_density=0.9,
            mixture_density_se=0.001,
            mixture_enthalpy=-35.0,
            mixture_enthalpy_se=0.02,
            pure_1={
                "density_g_cm3": 0.8,
                "density_se_g_cm3": 0.002,
                "enthalpy_kJ_mol_molecule": -27.0,
                "enthalpy_se_kJ_mol_molecule": 0.03,
            },
            pure_2={
                "density_g_cm3": 1.0,
                "density_se_g_cm3": 0.003,
                "enthalpy_kJ_mol_molecule": -40.0,
                "enthalpy_se_kJ_mol_molecule": 0.04,
            },
        )

        expected_volume = (0.4 * 32.0 + 0.6 * 74.0) / 0.9 - 0.4 * 32.0 / 0.8 - 0.6 * 74.0
        expected_enthalpy = -35.0 - 0.4 * -27.0 - 0.6 * -40.0
        self.assertAlmostEqual(result["excess_molar_volume_cm3_mol"], expected_volume)
        self.assertAlmostEqual(
            result["excess_molar_enthalpy_kJ_mol"],
            expected_enthalpy,
        )
        self.assertIsNotNone(result["excess_molar_volume_se_cm3_mol"])
        self.assertIsNotNone(result["excess_molar_enthalpy_se_kJ_mol"])

    def test_mbar_analyzes_reference_and_kij_target(self):
        rng = np.random.default_rng(42)
        frames = 500
        base_energy = rng.normal(-100.0, 0.2, frames)
        potential_kn = np.vstack((base_energy, base_energy + 0.1))
        volume_n = rng.normal(100.0, 0.2, frames)
        kinetic_n = rng.normal(300.0, 1.0, frames)
        frame_times = np.arange(frames, dtype=float) * 10.0
        states = (
            ParameterState("reference", KijMatrix()),
            ParameterState("rerun", KijMatrix(ch3_water=0.03)),
        )

        rows, overlap, diagnostics = _analyze_mbar(
            potential_kn,
            volume_n,
            kinetic_n,
            frame_times,
            temperature_k=298.15,
            pressure_mpa=0.1,
            total_mass_g_per_mol=1800.0,
            molecule_total=100,
            states=states,
        )

        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[1]["kij_ch3_water"], 0.03)
        self.assertEqual(overlap.shape, (2, 2))
        self.assertGreater(rows[0]["effective_samples"], 0)
        self.assertEqual(diagnostics["production_frames"], frames)


if __name__ == "__main__":
    unittest.main()
