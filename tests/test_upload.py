import tempfile
import unittest
from pathlib import Path

from augur2itol.upload import (TREE_EXTENSIONS, UploadError, collect_files,
                               stage_tree, upload)


class FakeComm:
    upload_output = "ok"
    tree_id = "12345"
    warnings = []


class FakeItol:
    """Stands in for itolapi.Itol so the assembly logic is covered offline."""

    def __init__(self, succeed=True):
        self.added = []
        self.params = {}
        self.comm = FakeComm()
        self._succeed = succeed

    def add_file(self, path):
        self.added.append(Path(path))

    def upload(self):
        return self._succeed

    def get_webpage(self):
        return "https://itol.embl.de/tree/12345"


def make_run(directory):
    out = Path(directory)
    (out / "itol").mkdir(parents=True)
    (out / "tree.nwk").write_text("(a:0.1,b:0.2);\n", encoding="utf-8")
    for name in ["dataset_colorstrip_country.txt", "dataset_labels.txt"]:
        (out / "itol" / name).write_text("LABELS\nDATA\n", encoding="utf-8")
    return out


class StageTreeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = make_run(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_newick_is_staged_under_an_accepted_extension(self):
        staged = stage_tree(self.out)
        self.assertTrue(staged.name.endswith(TREE_EXTENSIONS), staged.name)
        self.assertEqual(staged.read_text(encoding="utf-8"),
                         (self.out / "tree.nwk").read_text(encoding="utf-8"))

    def test_an_acceptable_tree_is_used_as_is(self):
        existing = self.out / "tree.tree"
        existing.write_text("(x,y);\n", encoding="utf-8")
        self.assertEqual(stage_tree(self.out), existing)

    def test_missing_tree_is_an_error(self):
        (self.out / "tree.nwk").unlink()
        with self.assertRaises(UploadError):
            stage_tree(self.out)


class CollectTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = make_run(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_tree_first_then_datasets_sorted_by_name(self):
        files = collect_files(self.out)
        self.assertTrue(files[0].name.endswith(TREE_EXTENSIONS))
        names = [p.name for p in files[1:]]
        self.assertEqual(names, sorted(names))
        self.assertEqual(len(files), 3)

    def test_no_datasets_is_an_error(self):
        for path in (self.out / "itol").iterdir():
            path.unlink()
        with self.assertRaises(UploadError):
            collect_files(self.out)


class UploadTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = make_run(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_missing_key_is_refused_before_any_request(self):
        with self.assertRaises(UploadError) as caught:
            upload(self.out, api_key="", client=FakeItol())
        self.assertIn("API key", str(caught.exception))

    def test_successful_upload_sends_tree_and_datasets(self):
        client = FakeItol()
        result = upload(self.out, api_key="key", client=client)
        self.assertEqual(result["tree_id"], "12345")
        self.assertEqual(len(client.added), 3)
        self.assertTrue(client.added[0].name.endswith(TREE_EXTENSIONS))
        self.assertEqual(client.params["APIkey"], "key")
        self.assertEqual(client.params["projectName"], "augur2itol")

    def test_server_rejection_is_reported_with_the_usual_cause(self):
        with self.assertRaises(UploadError) as caught:
            upload(self.out, api_key="key", client=FakeItol(succeed=False))
        self.assertIn("project name", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
