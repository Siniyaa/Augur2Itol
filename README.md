# augur2itol

**Nextstrain/Auspice JSON to iTOL annotations, with mutations linked to a protein structure.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.9%2B-informational)](#requirements)

`augur2itol` reads the Auspice JSON produced by `augur export v2` and writes

1. **iTOL annotation datasets** - labels, branch colours, colour strips, heatmaps, symbols,
   introduction markers, collapse instructions and node popups;
2. **a per-node mutation index**, cumulative from the root or branch-only;
3. **popup links into a 3D structure viewer** that highlights exactly the residues substituted
   on the clicked node;
4. **a quality-control report and a run manifest** recording the checksum of every input and
   output, the resolved configuration, and where each setting came from.

The core has no dependencies outside the Python standard library.

## Install

    pip install -e .                    # from a clone
    pip install -e '.[upload]'          # adds itolapi for automatic upload to iTOL

## Quick start

The repository ships with a public example: the Nextstrain Zika build (`example/zika.json`,
1,045 tips, assembled from GenBank records).

    augur2itol run \
      --auspice example/zika.json \
      --outdir out \
      --config example/zika_config.json \
      --plugins labels tree_colors colorstrip heatmap symbol introductions popup_structure

This writes `out/tree.nwk`, `out/mutations_index.json`, `out/qc_report.tsv`,
`out/run_manifest.json`, and one file per annotation in `out/itol/`. Upload `out/tree.nwk` to
iTOL and drag the dataset files onto the rendered tree, or upload everything at once after
setting `ITOL_APIKEY` in your environment:

    augur2itol upload --outdir out

The batch uploader identifies the tree by its extension, so `upload` stages a copy of
`tree.nwk` as `tree.tree.txt` before sending; the datasets are sent in filename order, which
is the order iTOL will show them in. The project named by `--project` must already exist in
your iTOL account, and project names are case-sensitive. Batch upload requires an active iTOL
subscription; without one, upload the same files through the website.

## Commands

| Command | Purpose |
|---|---|
| `augur2itol run` | Tree, mutation index, datasets, quality control and manifest. |
| `augur2itol tree` | Newick only (`--branch-lengths divergence\|time\|none`). |
| `augur2itol mutations` | Per-node mutation index (`--gene`, `--branch-only`). |
| `augur2itol validate-structure` | Check a residue offset against a PDB file. |
| `augur2itol upload` | Send the tree and every dataset to iTOL. |
| `augur2itol plugins` / `settings` | List the plugins, or every setting and its default. |

## Annotation plugins

| Plugin | Output | iTOL dataset |
|---|---|---|
| `labels` | `dataset_labels.txt` | `LABELS` |
| `tree_colors` | `dataset_tree_colors_<attr>.txt` | `TREE_COLORS` |
| `colorstrip` | `dataset_colorstrip_<attr>.txt` | `DATASET_COLORSTRIP` |
| `heatmap` | `dataset_heatmap_<attr>.txt` | `DATASET_HEATMAP` |
| `symbol` | `dataset_symbol_<attr>.txt` | `DATASET_SYMBOL` |
| `introductions` | `dataset_introductions_<focal>.txt`, `..._support.txt` | `DATASET_COLORSTRIP`, `DATASET_PIECHART` |
| `collapse` | `dataset_collapse.txt` | `COLLAPSE` |
| `popup_structure` | `dataset_popup_info.txt` | `POPUP_INFO` |

A plugin is a module exposing `NAME`, `DATASET_TYPE`, `DESCRIPTION` and `generate(context)`.
Modules inside `augur2itol/plugins/` are discovered automatically, and external packages can
register their own through the `augur2itol.plugins` entry-point group.

## Configuration

Settings come from four places, later ones winning: built-in defaults, a JSON file
(`--config`), the legacy `ITOL_*` environment variables, and `--set key=value` on the command
line. `augur2itol settings` lists every key. The run manifest records the resolved value *and
its source* for each one, so a figure can be traced back to the settings that produced it.

## Introductions

An introduction into a focal set of trait values `F` is a node whose reconstructed trait is in
`F`, whose parent's is not, and whose posterior support is at least `intro_min_confidence`.
Each event is reported with its inferred source, its support and the number of descendant tips,
so that one imported tip and an established clade are not counted as the same thing.
`focal_values` takes a list, which matters when one place appears under more than one label in
the metadata.

Counting state changes is only meaningful when the trait exists at internal nodes, which is
what `augur traits` produces. augur2itol measures how far the trait has been reconstructed and
warns rather than reporting a large and meaningless count: on the West Nile build, where
country is present on no internal node, the unguarded calculation returns 2,726 "introductions".

## Structure linking, and checking it

Positions are mapped with `structure_residue = position + offset`. An offset is only as good as
its evidence, so `validate-structure` checks it two ways: how many positions land on a residue
present in the model, and whether the amino acid observed there is the one the substitution
says should be there.

    augur2itol validate-structure --auspice example/zika.json \
      --structure example/5ire.pdb --gene ENV --offset 0
    # offset 0: 115/115 positions in model, identity agreement 99.1% (114/115)
    # verdict: consistent: reference residues match the model

`--scan LOW HIGH` ranks every offset in a range. Agreement near chance means the structure or
the offset is wrong. `example/wrong_structure_cdk2.pdb` is kept as a negative control: it is an
unrelated kinase, and no offset in the range -60 to +60 lifts agreement above 22.0%.

### Chains numbered independently

A virion or a complex holds more than one protein, and each chain is usually numbered from 1, so
no single offset can serve them all. `--auto-offset` aligns the gene's root sequence, which the
Auspice document carries, to each chain in turn: chains that align are kept with their own
offset, and chains of another protein are left out rather than read by accident.

    augur2itol validate-structure --auspice example/zika.json \
      --structure example/5ire.pdb --gene MP --auto-offset
    # offsets B=0, D=0, F=0: 24/24 positions in model, identity agreement 100.0% (24/24)

Every run also reports how far each chain has diverged from the reference, over all its modelled
residues rather than the substituted ones alone, so a structure of the right protein from a
distant strain is visible as a lower identity rather than passing unremarked:

    # chain identity to the reference: A 99.8% (500/501), C 99.8% (500/501), E 99.8% (500/501)

PDB 5IRE holds the envelope protein in chains A, C and E and the membrane protein in chains B,
D and F, both numbered from 1. Mapping `MP` with all six chains merged under one offset returns
8.3% agreement, because the envelope chains answer first at the residue numbers the two proteins
share; with the chains assigned it returns 100%. Offsets can also be given by hand, as
`--offset A=0,B=12`, and the same form is accepted by the `structure_offset` setting, so the
viewer links in the popups carry it too.

## Requirements

- Python 3.9 or later; no runtime dependencies for the core.
- `itolapi` and an iTOL API key for `augur2itol upload`.
- A browser for `docs/protein_viewer_3dmol.html`, which renders with 3Dmol.js.

## Tests

    python -m unittest discover -s tests -t . -v

The suite runs without study data. Continuous integration additionally runs the command line
over the bundled example and asserts that structure validation still agrees with the deposited
model.

## Evaluation

`EVALUATION/` holds the outputs behind the accompanying manuscript: the plugin table, the
comparison with existing converters, the runtime and reproducibility measurements over four
public Nextstrain builds, the structure validation, the correctness checks, and the verified
reference records.

## Licence

MIT. See [LICENSE](LICENSE).
