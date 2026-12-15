"""Command-line interface."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__, plugins
from .auspice import AuspiceDataset
from .config import DEFAULTS, Config
from .mutations import build_index, flatten_positions
from .newick import BRANCH_LENGTH_CHOICES, to_newick
from .pipeline import DEFAULT_PLUGINS, run


def _config_from(args) -> Config:
    return Config.assemble(
        path=getattr(args, "config", None),
        overrides=getattr(args, "set", None),
        use_env=not getattr(args, "no_env", False),
    )


def _add_common(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--config", type=Path, help="JSON file of settings.")
    parser.add_argument("--set", action="append", metavar="KEY=VALUE", default=[],
                        help="Override one setting; repeatable.")
    parser.add_argument("--no-env", action="store_true",
                        help="Ignore the legacy ITOL_* environment variables.")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="augur2itol",
        description="Convert Nextstrain/Auspice JSON into iTOL annotation datasets.",
    )
    parser.add_argument("--version", action="version", version=f"augur2itol {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Tree, mutation index, datasets, QC and manifest.")
    p_run.add_argument("--auspice", required=True, type=Path)
    p_run.add_argument("--outdir", required=True, type=Path)
    p_run.add_argument("--plugins", nargs="+", default=list(DEFAULT_PLUGINS))
    p_run.add_argument("--branch-lengths", choices=BRANCH_LENGTH_CHOICES, default="divergence")
    p_run.add_argument("--no-tree", action="store_true")
    p_run.add_argument("--no-mutations", action="store_true")
    p_run.add_argument("--quiet", action="store_true")
    _add_common(p_run)

    p_tree = sub.add_parser("tree", help="Write the Newick tree only.")
    p_tree.add_argument("--auspice", required=True, type=Path)
    p_tree.add_argument("--output", required=True, type=Path)
    p_tree.add_argument("--branch-lengths", choices=BRANCH_LENGTH_CHOICES, default="divergence")

    p_mut = sub.add_parser("mutations", help="Write the per-node mutation index.")
    p_mut.add_argument("--auspice", required=True, type=Path)
    p_mut.add_argument("--output", required=True, type=Path)
    p_mut.add_argument("--gene", default="")
    p_mut.add_argument("--branch-only", action="store_true",
                       help="Index only the branch leading to each node.")

    p_val = sub.add_parser("validate-structure",
                           help="Check a residue offset against a PDB file.")
    p_val.add_argument("--auspice", required=True, type=Path)
    p_val.add_argument("--structure", required=True, type=Path)
    p_val.add_argument("--gene", default="")
    p_val.add_argument("--offset", default="0", metavar="OFFSET",
                       help="One offset for every chain, or per chain as A=0,B=12.")
    p_val.add_argument("--auto-offset", action="store_true",
                       help="Derive the offset of each chain from the gene's root sequence, "
                            "and use only the chains that align to it.")
    p_val.add_argument("--chains", nargs="*", default=None)
    p_val.add_argument("--scan", nargs=2, type=int, metavar=("LOW", "HIGH"),
                       help="Rank every offset in this inclusive range.")
    p_val.add_argument("--output", type=Path)

    p_up = sub.add_parser("upload", help="Upload the run's tree and datasets to iTOL.")
    p_up.add_argument("--outdir", required=True, type=Path)
    p_up.add_argument("--api-key", default=None)
    p_up.add_argument("--tree-name", default="augur2itol")
    p_up.add_argument("--project", default="augur2itol")

    sub.add_parser("plugins", help="List the available annotation plugins.")
    sub.add_parser("settings", help="List every setting and its default.")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "run":
        run(args.auspice, args.outdir, config=_config_from(args),
            plugin_names=args.plugins, branch_lengths=args.branch_lengths,
            write_tree=not args.no_tree, write_mutations=not args.no_mutations,
            quiet=args.quiet)
        return 0

    if args.command == "tree":
        dataset = AuspiceDataset.from_path(args.auspice)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            to_newick(dataset, branch_lengths=args.branch_lengths) + "\n", encoding="utf-8")
        print(f"Wrote {args.output} ({len(dataset.leaves)} tips, "
              f"branch lengths: {args.branch_lengths})")
        return 0

    if args.command == "mutations":
        dataset = AuspiceDataset.from_path(args.auspice)
        genes = [args.gene] if args.gene else None
        index = build_index(dataset, genes=genes, cumulative=not args.branch_only)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(index, indent=1, sort_keys=True), encoding="utf-8")
        print(f"Wrote {args.output} ({len(index)} nodes)")
        return 0

    if args.command == "validate-structure":
        from .structure import (identity_to_reference, offsets_by_chain, parse_offset,
                                read_structure, scan_offsets, validate_mapping)

        dataset = AuspiceDataset.from_path(args.auspice)
        genes = [args.gene] if args.gene else None
        index = build_index(dataset, genes=genes, cumulative=True)
        mutations = sorted({m for record in index.values() for m in record["mutations"]})
        if args.gene:
            mutations = [m for m in mutations if m.startswith(f"{args.gene}:")]
        structure = read_structure(args.structure)
        if args.scan:
            low, high = args.scan
            reports = scan_offsets(mutations, structure, range(low, high + 1), args.chains)
            payload = {"scanned": [r.as_dict() for r in reports[:10]],
                       "best_offset": reports[0].offset if reports else None}
            best = reports[0] if reports else None
        else:
            offset = parse_offset(args.offset)
            if args.auto_offset:
                if not args.gene:
                    print("--auto-offset needs --gene, to know which sequence to align.",
                          file=sys.stderr)
                    return 2
                reference = dataset.reference_sequence(args.gene)
                if not reference:
                    print(f"The document carries no root sequence for {args.gene}, so an "
                          f"offset cannot be derived; supply --offset instead.", file=sys.stderr)
                    return 2
                offset = offsets_by_chain(reference, structure, args.chains)
                if not offset:
                    print(f"No chain of {args.structure} aligns to the {args.gene} reference, "
                          f"so the structure is probably of another protein.", file=sys.stderr)
                    return 2
            best = validate_mapping(mutations, structure, offset, args.chains)
            payload = {"report": best.as_dict()}
        reference = dataset.reference_sequence(args.gene) if args.gene else None
        if reference and best is not None:
            used = best.offsets or {c: (best.offset or 0) for c in best.chains}
            payload["chain_identity"] = identity_to_reference(reference, structure, used)
        payload["structure"] = {
            "path": str(args.structure),
            "chains": {c: list(structure.span(c)) for c in structure.chain_ids},
        }
        payload["mutations_considered"] = len(mutations)
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        if best is not None:
            if best.offsets is not None:
                shown = "offsets " + ", ".join(f"{c}={o}" for c, o in sorted(best.offsets.items()))
            else:
                shown = f"offset {best.offset}"
            print(f"{shown}: {best.positions_in_model}/{best.positions_total} "
                  f"positions in model, identity agreement "
                  f"{best.identity_agreement:.1%} ({best.identity_agree}/{best.identity_checked})")
            print(f"verdict: {best.verdict()}")
            identity = payload.get("chain_identity") or {}
            if identity:
                print("chain identity to the reference: " + ", ".join(
                    f"{chain} {values['identity']:.1%} ({values['matching']}/{values['compared']})"
                    for chain, values in sorted(identity.items())))
        return 0

    if args.command == "upload":
        from .upload import UploadError, upload

        try:
            result = upload(args.outdir, args.api_key, args.tree_name, args.project)
        except UploadError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        print(f"Uploaded {len(result['files'])} files. Tree {result['tree_id']}: {result['url']}")
        return 0

    if args.command == "plugins":
        for row in plugins.describe():
            print(f"{row['name']:<18} {row['dataset_type']:<34} {row['description']}")
        return 0

    if args.command == "settings":
        for key in sorted(DEFAULTS):
            print(f"{key:<28} {DEFAULTS[key]!r}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
