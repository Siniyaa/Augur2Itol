"""Upload a tree and every generated dataset to iTOL.

Two requirements of the batch uploader shape this module. The tree file is
recognised by its extension, which must be ``.tree``, ``.tree.txt`` or
``.jplace``; a Newick file named ``tree.nwk`` is rejected, so a copy under an
accepted name is staged here rather than left as a manual step for the user.
And the uploaded files are sorted by name on the server, which determines the
order the datasets appear in, so the datasets are sent in sorted order.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import List, Optional

#: Extensions the iTOL batch uploader recognises as the tree.
TREE_EXTENSIONS = (".tree", ".tree.txt", ".jplace")

STAGED_TREE_NAME = "tree.tree.txt"


class UploadError(RuntimeError):
    pass


def stage_tree(outdir) -> Path:
    """Return a tree file under a name the batch uploader accepts.

    If the run wrote ``tree.nwk``, a copy named ``tree.tree.txt`` is written
    beside it and kept in step with the original.
    """
    outdir = Path(outdir)
    for candidate in sorted(outdir.glob("tree*")):
        if candidate.name.endswith(TREE_EXTENSIONS):
            return candidate
    source = outdir / "tree.nwk"
    if not source.exists():
        raise UploadError(
            f"No tree in {outdir}. Run 'augur2itol run' first, or supply a file "
            f"named with one of {', '.join(TREE_EXTENSIONS)}."
        )
    staged = outdir / STAGED_TREE_NAME
    staged.write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
    return staged


def collect_files(outdir) -> List[Path]:
    """The tree followed by every dataset, in the order iTOL will sort them."""
    outdir = Path(outdir)
    tree = stage_tree(outdir)
    datasets = sorted((outdir / "itol").glob("dataset_*.txt"), key=lambda p: p.name)
    if not datasets:
        raise UploadError(f"No dataset files in {outdir / 'itol'}.")
    return [tree] + datasets


def upload(outdir, api_key: Optional[str] = None, tree_name: str = "augur2itol",
           project: str = "augur2itol", client=None) -> dict:
    """Send the tree and datasets to iTOL.

    ``client`` exists so that the assembly logic can be tested without a key
    and without contacting the service; leave it unset in normal use.
    """
    api_key = api_key or os.environ.get("ITOL_APIKEY", "")
    if not api_key:
        raise UploadError(
            "No iTOL API key. Set ITOL_APIKEY or pass --api-key. The batch "
            "uploader requires an active iTOL subscription; without one, upload "
            "the files through the web interface instead."
        )
    if client is None:  # pragma: no cover - requires the optional dependency
        try:
            from itolapi import Itol
        except ImportError as exc:
            raise UploadError(
                "itolapi is not installed: pip install 'augur2itol[upload]'"
            ) from exc
        client = Itol()

    files = collect_files(outdir)
    for path in files:
        client.add_file(Path(path))
    client.params["APIkey"] = api_key
    client.params["treeName"] = tree_name
    client.params["projectName"] = project
    if not client.upload():
        raise UploadError(
            "iTOL rejected the upload: {}. A common cause is a project name "
            "that does not already exist in the account; project names are "
            "case-sensitive.".format(getattr(client.comm, "upload_output", ""))
        )
    return {
        "tree_id": client.comm.tree_id,
        "url": client.get_webpage(),
        "files": [str(p) for p in files],
        "warnings": getattr(client.comm, "warnings", None),
    }
