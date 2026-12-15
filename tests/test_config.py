import json
import tempfile
import unittest
from pathlib import Path

from augur2itol.config import Config


class ConfigTests(unittest.TestCase):
    def test_defaults(self):
        config = Config.assemble(use_env=False)
        self.assertEqual(config.get("intro_min_confidence"), 0.8)
        self.assertEqual(config.provenance["intro_min_confidence"], "default")

    def test_file_then_env_then_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "settings.json"
            path.write_text(json.dumps({"colorstrip_top_n": 5}), encoding="utf-8")
            config = Config.assemble(
                path=path,
                overrides=["colorstrip_top_n=9"],
                environ={"ITOL_COLORSTRIP_TOP_N": "7"},
            )
            self.assertEqual(config.get("colorstrip_top_n"), 9)
            self.assertEqual(config.provenance["colorstrip_top_n"], "cli")

    def test_environment_overrides_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "settings.json"
            path.write_text(json.dumps({"colorstrip_top_n": 5}), encoding="utf-8")
            config = Config.assemble(path=path, environ={"ITOL_COLORSTRIP_TOP_N": "7"})
            self.assertEqual(config.get("colorstrip_top_n"), 7)
            self.assertTrue(config.provenance["colorstrip_top_n"].startswith("env:"))

    def test_list_coercion_from_comma_string(self):
        config = Config.assemble(use_env=False, overrides=["focal_values=A, B ,C"])
        self.assertEqual(config.get("focal_values"), ["A", "B", "C"])

    def test_bool_coercion(self):
        config = Config.assemble(use_env=False, overrides=["cumulative_mutations=0"])
        self.assertFalse(config.get("cumulative_mutations"))

    def test_unknown_setting_is_rejected(self):
        with self.assertRaises(KeyError):
            Config.assemble(use_env=False, overrides=["nonsense=1"])

    def test_malformed_override_is_rejected(self):
        with self.assertRaises(ValueError):
            Config.assemble(use_env=False, overrides=["no-equals-sign"])

    def test_structure_offset_takes_an_integer_or_per_chain_pairs(self):
        self.assertEqual(
            Config.assemble(use_env=False, overrides=["structure_offset=12"]).get("structure_offset"),
            12)
        self.assertEqual(
            Config.assemble(use_env=False,
                            overrides=["structure_offset=A=0,B=12"]).get("structure_offset"),
            "A=0,B=12")
        with self.assertRaises(ValueError):
            Config.assemble(use_env=False, overrides=["structure_offset=twelve"])

    def test_non_default_reports_only_changed(self):
        config = Config.assemble(use_env=False, overrides=["gene=HA"])
        self.assertEqual(config.non_default(), {"gene": "HA"})


if __name__ == "__main__":
    unittest.main()
