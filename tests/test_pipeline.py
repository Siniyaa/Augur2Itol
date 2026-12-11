import json
import tempfile
import unittest
from pathlib import Path

from augur2itol.cli import main
from augur2itol.config import Config
from augur2itol.pipeline import run

from .fixtures import write_tiny


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.auspice = write_tiny(self.tmp.name)
        self.outdir = Path(self.tmp.name) / "out"

    def tearDown(self):
        self.tmp.cleanup()

    def test_run_writes_tree_index_datasets_and_manifest(self):
        config = Config.assemble(use_env=False)
        config.set("focal_values", ["Focalia"])
        manifest = run(self.auspice, self.outdir, config=config,
                       plugin_names=["labels", "colorstrip", "introductions", "popup_structure"],
                       quiet=True)
        for name in ("tree.nwk", "mutations_index.json", "qc_report.tsv"):
            self.assertTrue((self.outdir / name).exists(), name)
        self.assertTrue((self.outdir / "run_manifest.json").exists())
        self.assertEqual(manifest["input"]["tips"], 5)
        self.assertIn("sha256", manifest["outputs"]["tree.nwk"])

    def test_two_runs_produce_identical_outputs(self):
        config = Config.assemble(use_env=False)
        first = run(self.auspice, self.outdir, config=config, quiet=True)
        second = run(self.auspice, Path(self.tmp.name) / "out2", config=config, quiet=True)
        self.assertEqual(
            {k: v["sha256"] for k, v in first["outputs"].items()},
            {k: v["sha256"] for k, v in second["outputs"].items()},
        )

    def test_manifest_records_where_each_setting_came_from(self):
        config = Config.assemble(use_env=False, overrides=["gene=E"])
        manifest = run(self.auspice, self.outdir, config=config, quiet=True)
        self.assertEqual(manifest["configuration_sources"]["gene"], "cli")
        self.assertEqual(manifest["configuration"]["gene"], "E")

    def test_quality_control_counts_missing_values(self):
        manifest = run(self.auspice, self.outdir, quiet=True)
        self.assertEqual(manifest["quality_control"]["tips_total"], 5)
        self.assertEqual(manifest["quality_control"]["nodes_missing_branch_length"], 0)

    def test_unknown_plugin_is_an_error(self):
        with self.assertRaises(KeyError):
            run(self.auspice, self.outdir, plugin_names=["nope"], quiet=True)


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.auspice = write_tiny(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_run_subcommand(self):
        outdir = Path(self.tmp.name) / "cli_out"
        code = main(["run", "--auspice", str(self.auspice), "--outdir", str(outdir),
                     "--no-env", "--quiet"])
        self.assertEqual(code, 0)
        self.assertTrue((outdir / "tree.nwk").exists())

    def test_tree_subcommand_writes_branch_lengths(self):
        output = Path(self.tmp.name) / "t.nwk"
        self.assertEqual(main(["tree", "--auspice", str(self.auspice),
                               "--output", str(output)]), 0)
        self.assertIn(":", output.read_text(encoding="utf-8"))

    def test_mutations_subcommand(self):
        output = Path(self.tmp.name) / "index.json"
        self.assertEqual(main(["mutations", "--auspice", str(self.auspice),
                               "--output", str(output), "--gene", "E"]), 0)
        index = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(index["TIP_B"]["mutations"], ["E:S20N", "E:D30E"])

    def test_plugins_and_settings_subcommands(self):
        self.assertEqual(main(["plugins"]), 0)
        self.assertEqual(main(["settings"]), 0)


if __name__ == "__main__":
    unittest.main()
