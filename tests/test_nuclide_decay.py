import contextlib
import copy
import io
import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import nuclide_decay
from nuclide_decay import InputError, _load_json, calculate


def make_dataset():
    return {
        "name": "unit-test synthetic data",
        "version": "1",
        "nuclides": [
            {
                "id": "A",
                "atomic_mass_u": 10,
                "half_life_s": None,
                "decay_data_available": True,
                "decay_modes": [],
                "reaction_data_available": True,
                "reactions": [
                    {
                        "channel": "capture",
                        "cross_section_barns": [
                            {"energy_mev": 0.1, "sigma_barns": 1.0},
                            {"energy_mev": 1.0, "sigma_barns": 1.0},
                        ],
                        "products": [{"nuclide": "B", "yield": 1}],
                        "energy_mev": 2.0,
                    }
                ],
            },
            {
                "id": "B",
                "atomic_mass_u": 10,
                "half_life_s": 2,
                "decay_data_available": True,
                "decay_modes": [
                    {"type": "beta", "branch_fraction": 1, "products": [{"nuclide": "C", "yield": 1}], "energy_mev": 1}
                ],
                "reaction_data_available": True,
                "reactions": [],
            },
            {
                "id": "C",
                "atomic_mass_u": 10,
                "half_life_s": None,
                "decay_data_available": True,
                "decay_modes": [],
                "reaction_data_available": True,
                "reactions": [],
            },
        ],
    }


def make_input():
    return {
        "sample_mass_g": 10,
        "mixture": [{"nuclide": "A", "mass_fraction": 1}],
        "neutron_spectrum": [{"energy_mev": 0.5, "flux_n_cm2_s": 1e24}],
        "irradiation_duration_s": 1,
        "cooling_duration_s": 1,
    }


class NuclideDecayTests(unittest.TestCase):
    def test_decay_chain_and_energy_are_accounted_once_per_stage(self):
        dataset = make_dataset()
        dataset["nuclides"][0]["reactions"] = []
        input_data = make_input()
        input_data["mixture"] = [{"nuclide": "B", "mass_fraction": 1}]
        input_data["neutron_spectrum"][0]["flux_n_cm2_s"] = 0
        input_data["irradiation_duration_s"] = 0
        input_data["cooling_duration_s"] = 2

        result = calculate(input_data, dataset)

        initial_atoms = 10 / 10 * 6.02214076e23
        self.assertAlmostEqual(result["inventory"]["reactor_exit"]["B"]["atoms"], initial_atoms)
        self.assertAlmostEqual(
            result["inventory"]["after_cooling"]["B"]["atoms"],
            initial_atoms / 2,
            delta=initial_atoms * 1e-12,
        )
        self.assertAlmostEqual(
            result["inventory"]["after_cooling"]["C"]["atoms"],
            initial_atoms / 2,
            delta=initial_atoms * 1e-12,
        )
        decay = result["energy"]["cooling"]["contributions"][0]
        self.assertAlmostEqual(decay["events"], initial_atoms / 2, delta=initial_atoms * 1e-12)
        self.assertAlmostEqual(decay["energy_mev"], initial_atoms / 2)

    def test_reaction_occurs_during_irradiation_but_not_cooling(self):
        input_data = make_input()
        input_data["irradiation_duration_s"] = 1
        input_data["cooling_duration_s"] = 3
        result = calculate(input_data, make_dataset())

        exit_inventory = result["inventory"]["reactor_exit"]
        final_inventory = result["inventory"]["after_cooling"]
        self.assertGreater(exit_inventory["B"]["atoms"], 0)
        self.assertGreater(exit_inventory["C"]["atoms"], 0)
        self.assertAlmostEqual(final_inventory["A"]["atoms"], exit_inventory["A"]["atoms"])
        self.assertAlmostEqual(
            final_inventory["B"]["atoms"],
            exit_inventory["B"]["atoms"] * 2 ** (-3 / 2),
            delta=exit_inventory["B"]["atoms"] * 1e-12,
        )
        reaction = next(item for item in result["energy"]["irradiation"]["contributions"] if item["kind"] == "reaction")
        self.assertAlmostEqual(reaction["energy_mev"], reaction["events"] * 2)
        self.assertFalse(any(item["kind"] == "reaction" for item in result["energy"]["cooling"]["contributions"]))
        self.assertIn('capture:', result["flowchart"])

    def test_mass_fractions_must_sum_to_one(self):
        input_data = make_input()
        input_data["mixture"][0]["mass_fraction"] = 0.9
        with self.assertRaisesRegex(InputError, "must sum to one"):
            calculate(input_data, make_dataset())

    def test_missing_data_is_reported_and_not_added_to_network(self):
        dataset = make_dataset()
        dataset["nuclides"][0]["reaction_data_available"] = False
        result = calculate(make_input(), dataset)

        self.assertTrue(any("A neutron-induced pathways not modeled due to missing data" in gap for gap in result["data_gaps"]))
        self.assertEqual([path["from"] for path in result["pathways"]], [])
        self.assertNotIn("B", result["inventory"]["reactor_exit"])

    def test_energy_totals_include_irradiation_and_cooling(self):
        result = calculate(make_input(), make_dataset())
        irradiation_total = result["energy"]["irradiation"]["total_energy_released_mev"]
        cooling_total = result["energy"]["cooling"]["total_energy_released_mev"]
        self.assertAlmostEqual(
            result["energy"]["total_energy_released_mev"],
            irradiation_total + cooling_total,
        )
        for stage in ("irradiation", "cooling"):
            reported = result["energy"][stage]
            self.assertAlmostEqual(
                reported["total_energy_released_j"],
                reported["total_energy_released_mev"] * 1.602176634e-13,
            )
            self.assertTrue(reported["complete"])

    def test_spectrum_requires_absolute_flux_and_valid_bins(self):
        input_data = make_input()
        input_data["neutron_spectrum"] = [{"energy_mev": 0.5}]
        with self.assertRaisesRegex(InputError, "flux_n_cm2_s"):
            calculate(input_data, make_dataset())

        input_data = make_input()
        input_data["neutron_spectrum"] = [
            {"energy_mev": 0.5, "flux_n_cm2_s": 1},
            {"energy_mev": 0.5, "flux_n_cm2_s": 1},
        ]
        with self.assertRaisesRegex(InputError, "strictly increasing"):
            calculate(input_data, make_dataset())

    def test_missing_energy_is_a_gap_and_marks_summary_incomplete(self):
        dataset = make_dataset()
        dataset["nuclides"][0]["reactions"][0].pop("energy_mev")
        result = calculate(make_input(), dataset)

        self.assertFalse(result["energy"]["irradiation"]["complete"])
        self.assertTrue(any("energy not modeled due to missing data" in gap for gap in result["data_gaps"]))

    def test_unusable_cross_section_range_is_reported_not_extrapolated(self):
        dataset = make_dataset()
        dataset["nuclides"][0]["reactions"][0]["cross_section_barns"] = [
            {"energy_mev": 2, "sigma_barns": 1},
            {"energy_mev": 3, "sigma_barns": 1},
        ]
        result = calculate(make_input(), dataset)

        self.assertFalse(any(path["kind"] == "reaction" for path in result["pathways"]))
        self.assertTrue(any("missing cross-section data" in gap for gap in result["data_gaps"]))

    def test_unknown_product_omits_the_entire_pathway(self):
        dataset = make_dataset()
        dataset["nuclides"][0]["reactions"][0]["products"] = [
            {"nuclide": "Missing-Nuclide", "yield": 1}
        ]

        result = calculate(make_input(), dataset)

        initial_atoms = 6.02214076e23
        self.assertAlmostEqual(
            result["inventory"]["reactor_exit"]["A"]["atoms"],
            initial_atoms,
            delta=initial_atoms * 1e-12,
        )
        self.assertFalse(result["pathways"])
        self.assertEqual(result["energy"]["irradiation"]["contributions"], [])
        self.assertTrue(any("Missing-Nuclide" in gap for gap in result["data_gaps"]))

    def test_unknown_decay_product_does_not_deplete_parent(self):
        dataset = make_dataset()
        dataset["nuclides"][1]["decay_modes"][0]["products"] = [
            {"nuclide": "Missing-Nuclide", "yield": 1}
        ]
        input_data = make_input()
        input_data["mixture"] = [{"nuclide": "B", "mass_fraction": 1}]
        input_data["neutron_spectrum"][0]["flux_n_cm2_s"] = 0
        input_data["irradiation_duration_s"] = 0

        result = calculate(input_data, dataset)

        initial_atoms = 6.02214076e23
        self.assertAlmostEqual(
            result["inventory"]["after_cooling"]["B"]["atoms"],
            initial_atoms,
            delta=initial_atoms * 1e-12,
        )
        self.assertFalse(result["pathways"])
        self.assertTrue(any("Missing-Nuclide" in gap for gap in result["data_gaps"]))

    def test_json_loader_rejects_duplicate_keys_and_invalid_utf8(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json"
            path.write_text('{"sample_mass_g": 1, "sample_mass_g": 2}', encoding="utf-8")
            with self.assertRaisesRegex(InputError, "duplicate JSON key"):
                _load_json(path)

            path.write_bytes(b"\xff")
            with self.assertRaisesRegex(InputError, "cannot read JSON file"):
                _load_json(path)

    def test_sum_of_durations_must_remain_finite(self):
        input_data = make_input()
        input_data["irradiation_duration_s"] = 1e308
        input_data["cooling_duration_s"] = 1e308

        with self.assertRaisesRegex(InputError, "non-finite sum"):
            calculate(input_data, make_dataset())

    def test_decay_branching_splits_inventory_and_energy_by_branch(self):
        dataset = make_dataset()
        dataset["nuclides"][1]["decay_modes"] = [
            {"type": "beta", "branch_fraction": 0.25, "products": [{"nuclide": "C", "yield": 1}], "energy_mev": 2},
            {"type": "alpha", "branch_fraction": 0.75, "products": [{"nuclide": "D", "yield": 1}], "energy_mev": 4},
        ]
        dataset["nuclides"].append({
            "id": "D",
            "atomic_mass_u": 10,
            "half_life_s": None,
            "decay_data_available": True,
            "decay_modes": [],
            "reaction_data_available": True,
            "reactions": [],
        })
        input_data = make_input()
        input_data["mixture"] = [{"nuclide": "B", "mass_fraction": 1}]
        input_data["neutron_spectrum"][0]["flux_n_cm2_s"] = 0
        input_data["irradiation_duration_s"] = 0
        input_data["cooling_duration_s"] = 2

        result = calculate(input_data, dataset)
        initial_atoms = 6.02214076e23
        final = result["inventory"]["after_cooling"]

        self.assertAlmostEqual(
            final["B"]["atoms"], initial_atoms / 2, delta=initial_atoms * 1e-12
        )
        self.assertAlmostEqual(
            final["C"]["atoms"], initial_atoms / 8, delta=initial_atoms * 1e-12
        )
        self.assertAlmostEqual(
            final["D"]["atoms"], 3 * initial_atoms / 8, delta=initial_atoms * 1e-12
        )
        branch_energy = result["energy"]["cooling"]["contributions"]
        self.assertAlmostEqual(
            branch_energy[0]["energy_mev"],
            initial_atoms * 0.5 * 0.25 * 2,
            delta=initial_atoms * 1e-12,
        )
        self.assertAlmostEqual(
            branch_energy[1]["energy_mev"],
            initial_atoms * 0.5 * 0.75 * 4,
            delta=initial_atoms * 1e-12,
        )

    def test_stiff_decay_remains_stable_over_many_half_lives(self):
        dataset = make_dataset()
        dataset["nuclides"][1]["half_life_s"] = 1e-6
        input_data = make_input()
        input_data["mixture"] = [{"nuclide": "B", "mass_fraction": 1}]
        input_data["neutron_spectrum"][0]["flux_n_cm2_s"] = 0
        input_data["irradiation_duration_s"] = 0
        input_data["cooling_duration_s"] = 1000

        result = calculate(input_data, dataset)
        final = result["inventory"]["after_cooling"]

        self.assertEqual(final["B"]["atoms"], 0)
        self.assertAlmostEqual(final["C"]["atoms"], 6.02214076e23, delta=6.02214076e11)

    def test_converging_pathways_share_node_and_total_stage_mass(self):
        dataset = make_dataset()
        a, b, _ = dataset["nuclides"]
        a["reactions"][0]["products"] = [{"nuclide": "C", "yield": 1}]
        b["half_life_s"] = None
        b["decay_modes"] = []
        b["reactions"] = [copy.deepcopy(a["reactions"][0])]
        for point in b["reactions"][0]["cross_section_barns"]:
            point["sigma_barns"] = 2
        input_data = make_input()
        input_data["mixture"] = [
            {"nuclide": "A", "mass_fraction": 0.5},
            {"nuclide": "B", "mass_fraction": 0.5},
        ]
        result = calculate(input_data, dataset)
        chart = result["flowcharts"]["irradiation"]

        mass = 5 * (1 - math.exp(-1)) + 5 * (1 - math.exp(-2))
        self.assertIn(f'n2["C<br/>{mass:.8g} g"]', chart)
        self.assertEqual(chart.count('["C<br/>'), 1)
        self.assertIn('n0 -->|"capture: 63.212056%; yield 1"| n2', chart)
        self.assertIn('n1 -->|"capture: 86.466472%; yield 1"| n2', chart)
        self.assertNotIn("-->", result["flowcharts"]["cooling"])

    def test_percentages_use_stage_available_atoms_and_cooling_inventory(self):
        dataset = make_dataset()
        dataset["nuclides"][0]["reactions"] = []
        input_data = make_input()
        input_data["mixture"] = [{"nuclide": "B", "mass_fraction": 1}]
        input_data["irradiation_duration_s"] = 0
        input_data["cooling_duration_s"] = 2
        result = calculate(input_data, dataset)

        self.assertIn("beta decay: 0%; yield 1", result["flowcharts"]["irradiation"])
        self.assertIn('beta decay: 50%; yield 1', result["flowcharts"]["cooling"])
        self.assertIn('["B<br/>5 g"]', result["flowcharts"]["cooling"])
        self.assertIn('["C<br/>5 g"]', result["flowcharts"]["cooling"])

        input_data["mixture"] = [
            {"nuclide": "A", "mass_fraction": 1},
            {"nuclide": "B", "mass_fraction": 0},
        ]
        chart = calculate(input_data, dataset)["flowcharts"]["cooling"]
        self.assertIn("beta decay: N/A; yield 1", chart)

    def test_duplicate_channels_and_multi_product_yields_keep_distinct_events(self):
        dataset = make_dataset()
        a, b, _ = dataset["nuclides"]
        b["half_life_s"] = None
        b["decay_modes"] = []
        first = a["reactions"][0]
        first["products"] = [{"nuclide": "B", "yield": 2}, {"nuclide": "C", "yield": 1}]
        second = copy.deepcopy(first)
        second["products"] = []
        for point in second["cross_section_barns"]:
            point["sigma_barns"] = 2
        a["reactions"].append(second)
        chart = calculate(make_input(), dataset)["flowcharts"]["irradiation"]

        self.assertIn('capture: 31.673764%; yield 2', chart)
        self.assertIn('capture: 31.673764%; yield 1', chart)
        self.assertIn('capture: 63.347529%"| s1', chart)
        self.assertIn('s1["Untracked sink"]', chart)

    def test_recycled_atoms_are_included_in_stage_availability(self):
        dataset = make_dataset()
        b = dataset["nuclides"][1]
        b["decay_modes"] = [
            {"type": "recycle", "branch_fraction": 0.5,
             "products": [{"nuclide": "B", "yield": 0.5}], "energy_mev": 1},
            {"type": "sink", "branch_fraction": 0.5, "products": [], "energy_mev": 1},
        ]
        input_data = make_input()
        input_data["mixture"] = [{"nuclide": "B", "mass_fraction": 1}]
        input_data["irradiation_duration_s"] = 0
        input_data["cooling_duration_s"] = 2
        result = calculate(input_data, dataset)
        events = result["energy"]["cooling"]["contributions"][0]["events"]
        available = 6.02214076e23 + 0.5 * events
        percentage = f"{events / available * 100:.8g}%"
        self.assertIn(f"recycle decay: {percentage}; yield 0.5", result["flowcharts"]["cooling"])
        self.assertIn(f"sink decay: {percentage}", result["flowcharts"]["cooling"])

    def test_intermediate_percentage_includes_atoms_produced_during_stage(self):
        result = calculate(make_input(), make_dataset())
        contributions = result["energy"]["irradiation"]["contributions"]
        events = {item["nuclide"]: item["events"] for item in contributions}
        percentage = f"{events['B'] / events['A'] * 100:.8g}%"
        self.assertIn(f"beta decay: {percentage}; yield 1", result["flowcharts"]["irradiation"])

    def test_decay_type_is_required_and_labels_are_escaped(self):
        dataset = make_dataset()
        mode = dataset["nuclides"][1]["decay_modes"][0]
        del mode["type"]
        with self.assertRaisesRegex(InputError, "decay mode type"):
            calculate(make_input(), dataset)
        mode["type"] = "  "
        with self.assertRaisesRegex(InputError, "decay mode type"):
            calculate(make_input(), dataset)
        mode["type"] = 'beta | "<x>"'
        chart = calculate(make_input(), dataset)["flowcharts"]["irradiation"]
        self.assertIn("beta &#124; &quot;&lt;x&gt;&quot; decay:", chart)

    def test_cli_writes_both_charts_replaces_file_and_reports_gaps(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            input_path = path / "input.json"
            dataset_path = path / "dataset.json"
            output_path = path / "flowcharts.md"
            input_path.write_text(json.dumps(make_input()), encoding="utf-8")
            dataset = make_dataset()
            dataset["nuclides"][0]["reaction_data_available"] = False
            dataset_path.write_text(json.dumps(dataset), encoding="utf-8")
            output_path.write_text("old output", encoding="utf-8")
            errors = io.StringIO()
            with mock.patch.object(nuclide_decay, "__file__", str(path / "nuclide_decay.py")):
                with contextlib.redirect_stderr(errors), contextlib.redirect_stdout(io.StringIO()) as stdout:
                    code = nuclide_decay.main(["--input", str(input_path), "--dataset", str(dataset_path)])
            self.assertEqual(code, 0)
            self.assertEqual(stdout.getvalue(), "")
            self.assertIn("data gap:", errors.getvalue())
            output = output_path.read_text(encoding="utf-8")
            self.assertEqual(output.count("```mermaid"), 2)
            self.assertIn("## Irradiation", output)
            self.assertIn("## Cooling", output)
            self.assertNotIn("old output", output)

    def test_cli_reports_output_write_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            input_path = path / "input.json"
            dataset_path = path / "dataset.json"
            input_path.write_text(json.dumps(make_input()), encoding="utf-8")
            dataset_path.write_text(json.dumps(make_dataset()), encoding="utf-8")
            errors = io.StringIO()
            with mock.patch.object(nuclide_decay, "__file__", str(path / "missing" / "nuclide_decay.py")):
                with contextlib.redirect_stderr(errors):
                    code = nuclide_decay.main(["--input", str(input_path), "--dataset", str(dataset_path)])
            self.assertEqual(code, 2)
            self.assertIn("error:", errors.getvalue())


if __name__ == "__main__":
    unittest.main()
