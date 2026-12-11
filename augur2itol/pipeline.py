"""The run: datasets, mutation index, Newick tree, quality control, manifest.

Every run writes a manifest recording the software version, the checksum of the
input, the resolved configuration and where each setting came from, the
checksum of every output and the time each stage took. Two runs of the same
version over the same input with the same configuration produce identical
outputs, and the manifest is what lets that be checked rather than asserted.
"""

from __future__ import annotations

import hashlib
import json
import platform
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from . import __version__, plugins
from .auspice import AuspiceDataset
from .config import Config
from .mutations import build_index, summarise
from .newick import to_newick
from .qc import collect, warnings, write_report

DEFAULT_PLUGINS = ("labels", "tree_colors", "colorstrip", "heatmap", "popup_structure")


def checksum(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(
    auspice_path,
    outdir,
    config: Optional[Config] = None,
    plugin_names: Optional[Sequence[str]] = None,
    branch_lengths: str = "divergence",
    write_tree: bool = True,
    write_mutations: bool = True,
    quiet: bool = False,
) -> dict:
    started = time.time()
    config = config or Config()
    outdir = Path(outdir)
    (outdir / "itol").mkdir(parents=True, exist_ok=True)
    timings: Dict[str, float] = {}

    stage = time.time()
    dataset = AuspiceDataset.from_path(auspice_path)
    timings["read_input"] = time.time() - stage

    manifest: Dict[str, object] = {
        "augur2itol_version": __version__,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "input": {"path": str(auspice_path), "sha256": checksum(auspice_path),
                  "nodes": len(dataset), "tips": len(dataset.leaves)},
        "configuration": config.as_dict(),
        "configuration_sources": config.provenance,
        "outputs": {},
        "plugin_reports": {},
    }
    outputs: Dict[str, str] = {}

    if write_tree:
        stage = time.time()
        newick = to_newick(dataset, branch_lengths=branch_lengths)
        tree_path = outdir / "tree.nwk"
        tree_path.write_text(newick + "\n", encoding="utf-8")
        outputs["tree.nwk"] = str(tree_path)
        timings["newick"] = time.time() - stage

    index: Dict[str, dict] = {}
    if write_mutations:
        stage = time.time()
        gene = config.get("gene") or None
        genes = [gene] if gene else None
        index = build_index(dataset, genes=genes,
                            cumulative=bool(config.get("cumulative_mutations", True)))
        index_path = outdir / "mutations_index.json"
        index_path.write_text(json.dumps(index, indent=1, sort_keys=True), encoding="utf-8")
        outputs["mutations_index.json"] = str(index_path)
        manifest["mutation_summary"] = summarise(index, gene)
        timings["mutation_index"] = time.time() - stage

    context = {
        "dataset": dataset,
        "config": config,
        "mutation_index": index,
        "outdir": outdir,
        "report": {},
    }

    stage = time.time()
    chosen = list(plugin_names if plugin_names is not None else DEFAULT_PLUGINS)
    for name in chosen:
        module = plugins.load(name)
        produced = module.generate(context)
        if not isinstance(produced, dict):
            raise TypeError(f"Plugin {name!r} must return a mapping of filename to text.")
        for filename, text in produced.items():
            path = outdir / "itol" / filename
            path.write_text(text, encoding="utf-8")
            outputs[filename] = str(path)
    timings["plugins"] = time.time() - stage
    manifest["plugins_run"] = chosen
    manifest["plugin_reports"] = context["report"]

    attributes = {config.get("colorstrip_attr"), config.get("tree_colors_attr"),
                  config.get("heatmap_attr"), config.get("symbol_attr"),
                  config.get("focal_trait")}
    report = collect(dataset, sorted(a for a in attributes if a), branch_lengths)
    write_report(report, outdir / "qc_report.tsv")
    outputs["qc_report.tsv"] = str(outdir / "qc_report.tsv")
    manifest["quality_control"] = report
    messages = warnings(report)
    for plugin_name, plugin_report in context["report"].items():
        for note in (plugin_report.get("notes") or []) if isinstance(plugin_report, dict) else []:
            messages.append(f"{plugin_name}: {note}")
    manifest["warnings"] = messages

    manifest["timings_seconds"] = {k: round(v, 4) for k, v in timings.items()}
    manifest["total_seconds"] = round(time.time() - started, 4)
    manifest["outputs"] = {
        name: {"path": path, "sha256": checksum(path), "bytes": Path(path).stat().st_size}
        for name, path in sorted(outputs.items())
    }
    (outdir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )

    if not quiet:
        print(f"augur2itol {__version__}: {len(dataset.leaves)} tips, "
              f"{len(outputs)} files in {manifest['total_seconds']:.2f} s -> {outdir}")
        for message in manifest["warnings"]:
            print(f"  warning: {message}")
    return manifest
