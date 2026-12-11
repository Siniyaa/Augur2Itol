import unittest

from augur2itol import plugins
from augur2itol.auspice import AuspiceDataset
from augur2itol.config import Config
from augur2itol.mutations import build_index
from augur2itol.plugins.introductions import find_introductions, reconstruction_quality

from .fixtures import tiny_auspice


def make_context(**overrides):
    dataset = AuspiceDataset(tiny_auspice())
    config = Config.assemble(use_env=False)
    for key, value in overrides.items():
        config.set(key, value)
    return {
        "dataset": dataset,
        "config": config,
        "mutation_index": build_index(dataset),
        "outdir": None,
        "report": {},
    }


class RegistryTests(unittest.TestCase):
    def test_every_builtin_plugin_is_discoverable(self):
        expected = {"labels", "tree_colors", "colorstrip", "heatmap", "symbol",
                    "introductions", "popup_structure", "collapse"}
        self.assertTrue(expected.issubset(set(plugins.names())))

    def test_unknown_plugin_raises(self):
        with self.assertRaises(KeyError):
            plugins.load("not_a_plugin")

    def test_describe_reports_dataset_types(self):
        types = {row["name"]: row["dataset_type"] for row in plugins.describe()}
        self.assertEqual(types["colorstrip"], "DATASET_COLORSTRIP")
        self.assertEqual(types["labels"], "LABELS")


class OutputFormatTests(unittest.TestCase):
    def test_each_plugin_emits_a_header_and_a_data_section(self):
        context = make_context(focal_values=["Focalia"], symbol_attr="region")
        for name in plugins.names():
            with self.subTest(plugin=name):
                for filename, text in plugins.load(name).generate(context).items():
                    self.assertTrue(filename.endswith(".txt"))
                    lines = text.splitlines()
                    self.assertIn("DATA", lines)
                    self.assertTrue(lines[0].isupper())
                    self.assertTrue(text.endswith("\n"))

    def test_colorstrip_groups_rare_categories(self):
        context = make_context(colorstrip_attr="country", colorstrip_top_n=1)
        plugins.load("colorstrip").generate(context)
        report = context["report"]["colorstrip"]
        self.assertEqual(report["categories_present"], 2)
        self.assertGreater(report["grouped_as_other"], 0)

    def test_popup_reports_mutations_when_the_index_is_supplied(self):
        context = make_context()
        plugins.load("popup_structure").generate(context)
        report = context["report"]["popup_structure"]
        self.assertEqual(report["popups"], 8)
        self.assertGreater(report["popups_with_mutations"], 0)

    def test_popup_contains_no_tab_characters(self):
        context = make_context()
        text = plugins.load("popup_structure").generate(context)["dataset_popup_info.txt"]
        for line in text.splitlines()[3:]:
            self.assertEqual(line.count("\t"), 2)

    def test_labels_use_configured_attributes(self):
        context = make_context(label_attrs=["country"])
        text = plugins.load("labels").generate(context)["dataset_labels.txt"]
        self.assertIn("TIP_A\tTIP_A | Elsewhere", text)
        self.assertNotIn("\tTIP |", text)  # identifiers are never abbreviated


class IntroductionTests(unittest.TestCase):
    def test_definition_counts_state_changes_above_threshold(self):
        dataset = AuspiceDataset(tiny_auspice())
        events = find_introductions(dataset, "country", ["Focalia"], 0.8)
        # NODE_1 qualifies (parent is Elsewhere, support 0.95);
        # TIP_E does not (support 0.60); TIP_B is already inside the focal clade.
        self.assertEqual([e["node"] for e in events], ["NODE_1"])
        self.assertEqual(events[0]["source"], "Elsewhere")
        self.assertEqual(events[0]["tips"], 4)

    def test_lowering_the_threshold_admits_the_weaker_event(self):
        dataset = AuspiceDataset(tiny_auspice())
        events = find_introductions(dataset, "country", ["Focalia"], 0.5)
        self.assertEqual({e["node"] for e in events}, {"NODE_1", "TIP_E"})

    def test_several_focal_values_are_treated_as_one_place(self):
        dataset = AuspiceDataset(tiny_auspice())
        events = find_introductions(dataset, "country", ["Focalia", "Elsewhere"], 0.0)
        self.assertEqual(events, [])

    def test_reconstruction_quality_is_reported(self):
        dataset = AuspiceDataset(tiny_auspice())
        quality = reconstruction_quality(dataset, "country")
        self.assertEqual(quality["internal_nodes"], 3)
        self.assertEqual(quality["reconstructed_fraction"], 1.0)

    def test_tip_only_trait_raises_a_note(self):
        payload = tiny_auspice()
        # strip the trait from every internal node, as a tip-only metadata
        # column would leave it
        def strip(node):
            if node.get("children"):
                node["node_attrs"].pop("country", None)
                for child in node["children"]:
                    strip(child)
        strip(payload["tree"])
        context = make_context(focal_values=["Focalia"])
        context["dataset"] = AuspiceDataset(payload)
        plugins.load("introductions").generate(context)
        report = context["report"]["introductions"]
        self.assertEqual(report["reconstruction"]["reconstructed_fraction"], 0.0)
        self.assertTrue(report["notes"])
        self.assertIn("augur traits", report["notes"][0])

    def test_no_focal_values_skips_the_plugin(self):
        context = make_context()
        self.assertEqual(plugins.load("introductions").generate(context), {})
        self.assertIn("skipped", context["report"]["introductions"])


if __name__ == "__main__":
    unittest.main()
