import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from types import SimpleNamespace
from unittest.mock import patch

from winpygromacs.__main__ import main
from winpygromacs.mbar_scan import KijMatrix, prompt_saved_mixture, prompt_excess_reference_paths
from winpygromacs.production import student_number_to_seed


class LiquidRunCliTests(unittest.TestCase):
    def test_rerun_menu_matches_in_either_order_and_filters_references(self):
        from winpygromacs.production import resolve_compound

        saved = [
            ((1101, 1921), 300, 1, {}, "/other"),
            ((1102, 1921), 300, 1, {"weight_percent_component1": "30"}, "/first"),
            ((1921, 1102), 300, 1, {"weight_percent_component1": "70"}, "/second"),
            ((1921, 1102), 300, 2, {"weight_percent_component1": "70"}, "/pressure"),
            ((1102, 1921), 310, 1, {"weight_percent_component1": "30"}, "/temp"),
            ((1102, 1921), 300, 1, {"weight_percent_component1": "60"}, "/other-wt"),
            ((1102,), 301, 1, {}, "/wrong-temperature"),
            ((1102,), 300, 1, {"complete_1ns_blocks": "0"}, "/short"),
            ((1102,), 300, 1, {"complete_1ns_blocks": "10"}, "/ethanol"),
            ((1921,), 300, 2, {}, "/wrong-pressure"),
            ((1921,), 300, 1, {}, "/water"),
        ]
        metadata = {"temperature_K": "300", "pressure_MPa": "1"}
        compounds = (resolve_compound(1102), resolve_compound(1921))
        with (
            patch("winpygromacs.mbar_scan._saved_runs", return_value=saved),
            patch("winpygromacs.mbar_scan._replica_metadata",
                  return_value=("/second", metadata, compounds, (), KijMatrix())),
            patch("builtins.input", side_effect=["1921", "1102", "bad", "0", "5", "2", "2", "", ""]),
            redirect_stdout(StringIO()) as output,
        ):
            self.assertEqual(prompt_saved_mixture(), "/second")
            self.assertIn("2. 70.000000 | 30.000000 | 300 | 1 | 2", output.getvalue())
            self.assertIn("3. 70.000000 | 30.000000 | 300 | 2 | 1", output.getvalue())
            self.assertIn("4. 70.000000 | 30.000000 | 310 | 1 | 1", output.getvalue())
            self.assertEqual(prompt_excess_reference_paths("/second"), ("/ethanol", "/water"))

    def test_rerun_mode_prompts_kij_and_runs_saved_replica(self):
        run_dir = "/home/student/run/system/replica-01"
        windows_run_dir = r"\\wsl$\Ubuntu\home\student\run\system\replica-01"
        kij = KijMatrix(0.01, 0.03, 0.04)
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "LiqMix",
                    "--run-dir",
                    windows_run_dir,
                    "--threads",
                    "2",
                ],
            ),
            patch("builtins.input", side_effect=["rerun"]),
            patch(
                "winpygromacs.wsl.to_linux_path",
                return_value=run_dir,
            ) as convert_path,
            patch(
                "winpygromacs.mbar_scan.prompt_kij_matrix",
                return_value=kij,
            ) as prompt_kij,
            patch(
                "winpygromacs.mbar_scan.prompt_excess_reference_paths",
                return_value=(
                    "/home/student/run/methanol/replica-01",
                    "/home/student/run/water/replica-01",
                ),
            ) as prompt_references,
            patch(
                "winpygromacs.mbar_scan.run_kij_mbar_rerun",
                return_value="/home/student/run/mbar-kij",
            ) as rerun,
            redirect_stdout(StringIO()),
        ):
            main()

        convert_path.assert_called_once_with(windows_run_dir)
        prompt_kij.assert_called_once_with(run_dir)
        prompt_references.assert_called_once_with(run_dir)
        rerun.assert_called_once_with(
            run_dir,
            kij,
            threads=2,
            pure_reference_run_dirs=(
                "/home/student/run/methanol/replica-01",
                "/home/student/run/water/replica-01",
            ),
        )

    def test_energy_cli_converts_windows_run_dir(self):
        windows_run_dir = r"\\wsl$\Ubuntu\home\student\run"
        linux_run_dir = "/home/student/run"
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "energy",
                    "--run-dir",
                    windows_run_dir,
                    "--terms",
                    "Potential",
                ],
            ),
            patch(
                "winpygromacs.wsl.to_linux_path",
                return_value=linux_run_dir,
            ) as convert_path,
            patch(
                "winpygromacs.wsl.extract_energy",
                return_value=SimpleNamespace(stdout="", stderr=""),
            ) as extract,
            redirect_stdout(StringIO()),
        ):
            main()

        convert_path.assert_called_once_with(windows_run_dir)
        extract.assert_called_once_with(linux_run_dir, ["Potential"], "smoke")

    def test_interactive_binary_run_passes_composition_and_seed(self):
        output = StringIO()
        answers = [
            "test",
            "3000",
            "0.1",
            "0.1",
            "0.2",
            "6",
            "1101",
            "1921",
            "50",
            "300.0",
            "0.2",
            "3",
            "",
            "",
        ]
        with (
            patch.object(sys, "argv", ["winpygromacs", "LiqMix"]),
            patch("builtins.input", side_effect=answers) as prompt,
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(output),
        ):
            main()

        system = run.call_args.args[0]
        self.assertEqual([component.count for component in system.components], [1080, 1920])
        self.assertEqual(run.call_args.kwargs["seed"], 12003)
        self.assertEqual(run.call_args.kwargs["temperature_k"], 300.0)
        self.assertEqual(run.call_args.kwargs["pressure_mpa"], 0.2)
        self.assertEqual(run.call_args.kwargs["nvt_ns"], 0.1)
        self.assertEqual(run.call_args.kwargs["npt_ns"], 0.1)
        self.assertEqual(run.call_args.kwargs["production_ns"], 0.2)
        self.assertEqual(run.call_args.kwargs["threads"], 6)
        self.assertEqual(run.call_args.kwargs["molecule_total"], 3000)
        self.assertIn("Using generated random seed: 12003", output.getvalue())
        self.assertIn("Liquid simulation results (WSL): /tmp/results", output.getvalue())
        self.assertIn("Smoke-test reference: pure methanol", output.getvalue())
        self.assertIn("seed 12001", output.getvalue())
        self.assertIn(
            "P=0.402223 bar; potential=-109229 kJ/mol system",
            output.getvalue(),
        )
        self.assertIn("Density=0.78319980 g/cm^3", output.getvalue())
        self.assertIn("not exact pass/fail targets", output.getvalue())
        self.assertIn("Smoke-test reference: pure water", output.getvalue())
        self.assertIn("P=17.4816 bar; potential=-143499 kJ/mol system", output.getvalue())
        self.assertIn("Density=0.99692988 g/cm^3", output.getvalue())
        self.assertIn("Enthalpy=-40.40337531 kJ/mol molecule", output.getvalue())
        self.assertIn("Smoke-test reference: 50 wt% methanol/water", output.getvalue())
        self.assertIn("1080 methanol + 1920 water molecules", output.getvalue())
        self.assertIn("P=-8.11255 bar; potential=-133338 kJ/mol system", output.getvalue())
        self.assertIn("Density=0.91045771 g/cm^3", output.getvalue())
        self.assertIn("Enthalpy=-36.56255252 kJ/mol molecule", output.getvalue())
        prompt_text = [call.args[0] for call in prompt.call_args_list]
        self.assertTrue(prompt_text[0].startswith("Run type"))
        self.assertTrue(prompt_text[1].startswith("Total molecule count"))
        self.assertTrue(prompt_text[2].startswith("NVT equilibration"))
        self.assertTrue(prompt_text[3].startswith("NPT equilibration"))
        self.assertTrue(prompt_text[4].startswith("Production"))
        self.assertTrue(prompt_text[5].startswith("GROMACS CPU threads"))
        self.assertTrue(prompt_text[6].startswith("First compound"))

    def test_production_binary_accepts_and_passes_custom_kij(self):
        answers = [
            "production",
            "",
            "",
            "",
            "",
            "",
            "1101",
            "1921",
            "50",
            "",
            "",
            "1",
            "",
            "Y",
            "-0.073",
        ]
        output = StringIO()
        with (
            patch.object(sys, "argv", ["winpygromacs", "LiqMix"]),
            patch("builtins.input", side_effect=answers),
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(output),
        ):
            main()

        self.assertEqual(run.call_args.kwargs["kij"], KijMatrix(ch3_water=-0.073))
        self.assertIn("Reference Kij matrix (Lorentz-Berthelot)", output.getvalue())
        self.assertIn("Updated Kij matrix:", output.getvalue())

    def test_interactive_duration_defaults_use_production_run_lengths(self):
        answers = ["production", "", "", "", "", "", "1101", "", "", "", "1"]
        output = StringIO()
        with (
            patch.object(sys, "argv", ["winpygromacs", "LiqMix"]),
            patch("builtins.input", side_effect=answers),
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(output),
        ):
            main()

        self.assertEqual(run.call_args.kwargs["nvt_ns"], 1.0)
        self.assertEqual(run.call_args.kwargs["npt_ns"], 2.0)
        self.assertEqual(run.call_args.kwargs["production_ns"], 10.0)
        self.assertEqual(run.call_args.kwargs["threads"], 4)
        self.assertNotIn("Smoke-test reference sample", output.getvalue())

    def test_interactive_test_run_defaults_use_smoke_durations(self):
        answers = ["test", "", "", "", "", "", "1101", "", "", "", "1"]
        with (
            patch.object(sys, "argv", ["winpygromacs", "LiqMix"]),
            patch("builtins.input", side_effect=answers),
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(StringIO()),
        ):
            main()

        self.assertEqual(run.call_args.kwargs["nvt_ns"], 0.1)
        self.assertEqual(run.call_args.kwargs["npt_ns"], 0.1)
        self.assertEqual(run.call_args.kwargs["production_ns"], 0.2)
        self.assertEqual(run.call_args.kwargs["threads"], 4)

    def test_test_run_prompts_for_kij_in_alcohol_binary_mixture(self):
        answers = [
            "test", *[""] * 7,
            "",  # Press Enter to acknowledge the mixture warning.
            "y", "-0.03",  # Change the Kij matrix and set CH3-CH2.
        ]
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "LiqMix",
                    "--component1-id",
                    "1101",
                    "--component2-id",
                    "1105",
                    "--weight-percent-1",
                    "50",
                    "--seed",
                    "12001",
                ],
            ),
            patch("builtins.input", side_effect=answers),
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(StringIO()),
        ):
            main()

        self.assertEqual(
            run.call_args.kwargs["kij"],
            KijMatrix(ch3_ch2=-0.03),
        )

    def test_interactive_molecule_count_can_be_overridden(self):
        answers = ["production", "120", "", "", "", "", "1101", "", "", "", "1"]
        with (
            patch.object(sys, "argv", ["winpygromacs", "LiqMix"]),
            patch("builtins.input", side_effect=answers),
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(StringIO()),
        ):
            main()

        system = run.call_args.args[0]
        self.assertEqual(system.molecule_count, 120)
        self.assertEqual(run.call_args.kwargs["molecule_total"], 120)

    def test_student_replica_numbers_generate_distinct_seeds(self):
        self.assertEqual(student_number_to_seed(1), 12001)
        self.assertEqual(student_number_to_seed(2), 12002)

        with self.assertRaisesRegex(ValueError, "Student/replica number"):
            student_number_to_seed(0)

        with self.assertRaisesRegex(ValueError, "Student/replica number"):
            student_number_to_seed(2147471648)

        with self.assertRaisesRegex(ValueError, "Student/replica number"):
            student_number_to_seed(1.5)

    def test_explicit_seed_option_keeps_the_requested_seed(self):
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "LiqMix",
                    "--component1-id",
                    "1101",
                    "--temperature-k",
                    "300",
                    "--pressure-mpa",
                    "0.1",
                    "--nvt-ns",
                    "1",
                    "--npt-ns",
                    "2",
                    "--production-ns",
                    "10",
                    "--threads",
                    "6",
                    "--seed",
                    "81237",
                ],
            ),
            patch("builtins.input", side_effect=["production", ""]),
            patch(
                "winpygromacs.production.run_custom_liquid",
                return_value="/tmp/results",
            ) as run,
            redirect_stdout(StringIO()),
        ):
            main()

        self.assertEqual(run.call_args.kwargs["seed"], 81237)
        self.assertEqual(run.call_args.kwargs["threads"], 6)

    def test_invalid_thread_count_is_rejected_before_prompting(self):
        error = StringIO()
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "LiqMix",
                    "--component1-id",
                    "1101",
                    "--threads",
                    "0",
                ],
            ),
            patch("builtins.input") as prompt,
            patch("winpygromacs.production.run_custom_liquid") as run,
            redirect_stderr(error),
            self.assertRaises(SystemExit) as raised,
        ):
            main()

        self.assertEqual(raised.exception.code, 2)
        self.assertIn("GROMACS CPU thread count must be at least 1", error.getvalue())
        prompt.assert_not_called()
        run.assert_not_called()

    def test_unparameterized_component_is_rejected_before_running(self):
        error = StringIO()
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "LiqMix",
                    "--component1-id",
                    "1103",
                    "--seed",
                    "81237",
                ],
            ),
            patch("builtins.input") as prompt,
            patch("winpygromacs.production.run_custom_liquid") as run,
            redirect_stderr(error),
            self.assertRaises(SystemExit) as raised,
        ):
            main()

        self.assertEqual(raised.exception.code, 2)
        self.assertIn("no configured GROMACS topology", error.getvalue())
        prompt.assert_not_called()
        run.assert_not_called()

    def test_invalid_duration_is_rejected_before_running(self):
        error = StringIO()
        with (
            patch.object(
                sys,
                "argv",
                [
                    "winpygromacs",
                    "LiqMix",
                    "--component1-id",
                    "1101",
                    "--temperature-k",
                    "298.15",
                    "--pressure-mpa",
                    "0.1",
                    "--nvt-ns",
                    "0",
                    "--npt-ns",
                    "0.1",
                    "--production-ns",
                    "0.2",
                    "--seed",
                    "81237",
                ],
            ),
            patch("winpygromacs.production.run_custom_liquid") as run,
            redirect_stderr(error),
            self.assertRaises(SystemExit) as raised,
        ):
            main()

        self.assertEqual(raised.exception.code, 2)
        self.assertIn("durations must be finite and greater than zero", error.getvalue())
        run.assert_not_called()


if __name__ == "__main__":
    unittest.main()
