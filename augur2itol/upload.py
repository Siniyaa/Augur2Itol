"""Upload a tree and every generated dataset to iTOL.

The previous version uploaded a fixed subset of files under a filename the
pipeline did not produce. This uploads the tree written by this run together
with every dataset in the output directory, and reports what it sent.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import List, Optional


class UploadError(RuntimeError):
    pass


def collect_files(outdir) -> List[Path]:
    outdir = Path(outdir)
    tree = outdir / "tree.nwk"
    if not tree.exists():
        raise UploadError(f"No tree at {tree}. Run 'augur2itol run' first.")
    datasets = sorted((outdir / "itol").glob("dataset_*.txt"))
    return [tree] + datasets


def upload(outdir, api_key: Optional[str] = None, tree_name: str = "augur2itol",
           project: str = "augur2itol") -> dict:
    api_key = api_key or os.environ.get("ITOL_APIKEY", "")
    if not api_key:
        raise UploadError(
            "No iTOL API key. Set ITOL_APIKEY or pass --api-key. "
            "A key requires an iTOL account with batch upload enabled."
        )
    try:
        from itolapi import Itol
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise UploadError("itolapi is not installed: pip install 'augur2itol[upload]'") from exc

    files = collect_files(outdir)
    client = Itol()
    for path in files:
        client.add_file(Path(path))
    client.params["APIkey"] = api_key
    client.params["treeName"] = tree_name
    client.params["projectName"] = project
    if not client.upload():
        raise UploadError(f"iTOL rejected the upload: {client.comm.upload_output}")
    return {
        "tree_id": client.comm.tree_id,
        "url": client.get_webpage(),
        "files": [str(p) for p in files],
        "warnings": client.comm.warnings,
    }
