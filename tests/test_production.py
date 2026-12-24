import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from winpygromacs.production import (
    KijMatrix,
    SUPPORTED_COMPOUNDS,
    _mdp_text,
    _packmol_input,
    _production_monitor_command,
    _template_atoms,
    _find_packmol,
    _methanol_summary_fields,
    _topology_text,
    _standard_error,
    box_length_nm,
    create_custom_system,
    create_system,
    format_kij_matrix,
    prompt_production_kij,
    validate_state_point,
    resolve_compound,
)


class ProductionInputTests(unittest.TestCase):
    def test_replica_standard_error_uses_between_replica_means(self):
        self.assertAlmostEqual(_standard_error([1.0, 3.0]), 1.0)
        self.assertIsNone(_standard_error([1.0]))

    def test_methanol_specific_summary_fields_are_blank_when_methanol_is_absent(self):
        octanol_water = create_custom_system(1132, 1921, 50.0, 3000)

        self.assertEqual(
            _methanol_summary_fields(octanol_water),
            {
                "methanol_molecules": "",
                "methanol_mole_fraction": "",
                "methanol_weight_fraction": "",
            },
        )

    def test_methanol_summary_fields_report_real_composition(self):
        methanol_water = create_custom_system(1101, 1921, 50.0, 3000)

        fields = _methanol_summary_fields(methanol_water)

        self.assertEqual(fields["methanol_molecules"], 1080)
        self.assertEqual(fields["methanol_mole_fraction"], "0.36000000")
        self.assertAlmostEqual(
            float(fields["methanol_weight_fraction"]),
            methanol_water.methanol_weight_fraction,
        )

    def test_packmol_found_in_conda_prefix_without_path_activation(self):
        with TemporaryDirectory() as temporary:
            executable = Path(temporary) / "Library" / "bin" / "packmol.exe"
            executable.parent.mkdir(parents=True)
            executable.touch()
            with patch("winpygromacs.production.shutil.which", return_value=None):
                with patch("winpygromacs.production.sys.prefix", temporary):
                    self.assertEqual(_find_packmol(), str(executable))

    def test_50_weight_percent_counts_for_3000_molecules(self):
        system = create_system("mixture", 3000)
        self.assertEqual((system.methanol_count, system.water_count), (1080, 1920))
        self.assertAlmostEqual(system.methanol_weight_fraction, 0.5, delta=0.001)

    def test_pure_water_box_fits_production_cutoff_with_small_pilot_neighbor_list(self):
        system = create_system("water", 1000)
        self.assertGreater(box_length_nm(system) / 2.0, 1.5)
        mdp = _mdp_text("nvt", system, 5000, 12345, 20)
        self.assertIn("nstlist = 20", mdp)
        self.assertIn("rcoulomb = 1.4", mdp)

    def test_production_settings_and_topology(self):
        system = create_system("mixture", 3000)
        mdp = _mdp_text("prod", system, 5000000, 12345, 100)
        topology = _topology_text(system)
        packmol = _packmol_input(system, box_length_nm(system), 12345)
        box_angstrom = box_length_nm(system) * 10.0

        self.assertIn("dt = 0.002", mdp)
        self.assertIn("nsteps = 5000000", mdp)
        self.assertIn("pcoupl = Parrinello-Rahman", mdp)
        self.assertIn("ref-p = 1.0", mdp)
        self.assertIn("DispCorr = EnerPres", mdp)
        self.assertIn('#include "alcohols.itp"', topology)
        self.assertIn('#include "tip4p2005.itp"', topology)
        self.assertIn("METHANOL  1080", topology)
        self.assertIn("SOL       1920", topology)
        self.assertIn("number 1080", packmol)
        self.assertIn("number 1920", packmol)
        self.assertIn(
            f"pbc {box_angstrom:.4f} {box_angstrom:.4f} {box_angstrom:.4f}",
            packmol,
        )
        self.assertNotIn("inside box", packmol)

    def test_dippr_ids_resolve_to_bundled_molecule_templates(self):
        expected_names = {
            1101: ["C1", "O", "H"],
            1102: ["C1", "C2", "O", "H"],
            1105: ["C1", "C2", "C3", "C4", "O", "H"],
            1132: [*(f"C{index}" for index in range(1, 9)), "O", "H"],
            1921: ["OW", "HW1", "HW2", "MW"],
        }
        self.assertEqual(set(SUPPORTED_COMPOUNDS), set(expected_names))
        for dippr_id, atom_names in expected_names.items():
            compound = resolve_compound(dippr_id)
            self.assertEqual(
                [atom[0] for atom in _template_atoms(compound)],
                atom_names,
            )

    def test_custom_50_weight_percent_methanol_water_uses_requested_seed(self):
        system = create_custom_system(1101, 1921, 50.0, 3000)
        self.assertEqual(
            [component.count for component in system.components],
            [1080, 1920],
        )
        self.assertAlmostEqual(system.first_weight_fraction, 0.5, delta=0.001)
        topology = _topology_text(system)
        packmol = _packmol_input(system, box_length_nm(system), 81237)
        self.assertIn("METHANOL  1080", topology)
        self.assertIn("SOL       1920", topology)
        self.assertIn("seed 81237", packmol)
        self.assertIn("component-1101.pdb", packmol)
        self.assertIn("component-1921.pdb", packmol)
        nvt_mdp = _mdp_text("nvt", system, 500000, 81237, 100)
        self.assertIn("gen-seed = 81237", nvt_mdp)

    def test_unsupported_dippr_id_reports_available_parameterized_choices(self):
        with self.assertRaisesRegex(ValueError, "1103.*no configured GROMACS topology"):
            create_custom_system(1103, None, None, 3000)

    def test_missing_topology_file_is_reported_before_run(self):
        with patch("winpygromacs.production.Path.is_file", return_value=False):
            with self.assertRaisesRegex(ValueError, "Missing GROMACS topology"):
                resolve_compound(1101)

    def test_temperature_and_mpa_pressure_are_written_to_gromacs_inputs(self):
        system = create_custom_system(1101, None, None, 3000)
        pressure_bar = validate_state_point(300.0, 0.2)
        nvt = _mdp_text(
            "nvt", system, 500000, 12345, 100, temperature_k=300.0,
            pressure_bar=pressure_bar,
        )
        npt = _mdp_text(
            "npt", system, 1000000, 12345, 100, temperature_k=300.0,
            pressure_bar=pressure_bar,
        )
        self.assertIn("ref-t = 300.0", nvt)
        self.assertIn("gen-temp = 300.0", nvt)
        self.assertIn("ref-t = 300.0", npt)
        self.assertIn("ref-p = 2.0", npt)
        with self.assertRaisesRegex(ValueError, "Temperature"):
            validate_state_point(0.0, 0.1)
        with self.assertRaisesRegex(ValueError, "Pressure"):
            validate_state_point(298.15, 0.0)

    def test_production_kij_prompt_defaults_to_lorentz_berthelot(self):
        output = StringIO()
        with (
            patch("builtins.input", return_value="") as prompt,
            redirect_stdout(output),
        ):
            result = prompt_production_kij(carbon_count=1)

        self.assertEqual(result, KijMatrix())
        prompt.assert_called_once_with("Change Kij matrix? [y/N]: ")
        self.assertIn(format_kij_matrix(KijMatrix()), output.getvalue())

    def test_production_kij_prompt_accepts_uppercase_yes_and_negative_methanol_kij(self):
        output = StringIO()
        with (
            patch("builtins.input", side_effect=["Y", "-0.073"]) as prompt,
            redirect_stdout(output),
        ):
            result = prompt_production_kij(carbon_count=1)

        self.assertEqual(result, KijMatrix(ch3_water=-0.073))
        self.assertEqual(
            [call.args[0] for call in prompt.call_args_list],
            ["Change Kij matrix? [y/N]: ", "kij(CH3,H2O) [0]: "],
        )
        self.assertIn("Updated Kij matrix:", output.getvalue())

    def test_production_monitor_waits_for_prod_log(self):
        run_dir = "/home/student/gromacs-work/run/system/replica-01"
        command = _production_monitor_command(run_dir)

        production_log = "/home/student/gromacs-work/run/system/replica-01/prod.log"
        self.assertIn(f'while [ ! -f "{production_log}" ]', command)
        self.assertIn(f'tail -n 20 -f "{production_log}"', command)


if __name__ == "__main__":
    unittest.main()
