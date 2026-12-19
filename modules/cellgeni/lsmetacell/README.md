# cellgeni/lsmetacell

LSMetacell (library size-stabilised metacells; Zhang & Zhu 2025) within the groups of an obs column. Each group's
metacells hold nearly equal total counts, which keeps library size differences from biasing gene-gene correlations
between metacells (co-expression networks such as WGCNA). Written from the paper's Algorithm 1, not from the authors'
R package; CPU only.

```nextflow
nextflow.enable.types = true
include { LSMETACELL } from 'cellgeni/lsmetacell'

LSMETACELL(channel.of(record(id: 'S1.gex.counts.lsmetacell', adata: file('S1.gex.h5ad'), counts_key: null,
                             output_prefix: null, meta: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | AnnData object with the counts (`.h5ad` or `.zarr`), staged under `input/`; supplies the barcodes and the grouping column |
| `counts_key` | String? | Element with the counts: `X`, `layers/<name>` or `raw/X` (default `X`) |
| `output_prefix` | String? | Output prefix (default `id`) |
| `meta` | Record? | Passed through unchanged; not read by the script |

## Output record

`record(id, meta, membership, summary)`:

- `<prefix>.membership.csv` — `barcode,metacell`, one row per cell. Metacells are named `<group>_<n>`; a cell
  whose group is missing gets an empty `metacell`, which means unassigned.
- `<prefix>.lsmetacell.json` — `n_cells`, `n_metacells`, `n_groups`, `unassigned`, `metacell_size` (cells per
  metacell: min/median/max), `metacell_library` (total count per metacell), `library_to_target` (each metacell's
  total count over its group's target: min/median/max and `cv`, the coefficient of variation the method keeps low),
  `singletons` (metacells of one cell), `seed`, `parameters`, tool versions, `runtime_s` and `peak_rss_mb`.

## Options

- `ext.args`: `--constrain-by <obs column>` is **required**. Also `--metacell-size` (default 75: the target library
  size, in median library sizes of the group), `--n-top-genes` (default 2000; 0 for every gene with counts in the
  group), `--max-group` (default 20000) and `--seed` (default 0).

## How it builds metacells

Within each group of `--constrain-by`, with a target library size $\mu_L$ of `--metacell-size` times the group's
median library size (a library is a cell's total count):

1. **Seed** a metacell with the group's unassigned cell of the smallest library.
2. **Grow** it: draw a candidate from the group's unassigned cells with a probability proportional to its mean
   similarity to the metacell's cells, and keep it only if that brings the metacell's total count closer to $\mu_L$
   (or leaves it as close). Repeat while the total is below $\mu_L$ and some cell would bring it closer.
3. **Next seed**, until every cell of the group is in a metacell.

The similarity of two cells is the Pearson correlation of their log-normalised expression (counts scaled to 10,000
per cell, then log1p) over the group's `--n-top-genes` highly variable genes (scanpy's `seurat` flavour, chosen
within the group).

## Behaviour worth knowing

- **Sizes are set in counts, not cells.** A metacell aims at `--metacell-size` times its group's median library, so
  it holds about that many cells of median depth, fewer deep cells or more shallow ones. Groups of deeper cells get a
  larger target; metacells are equalised within a group, not across groups.
- **The paper's draw-then-reject, without the rejections.** The paper draws a candidate from every unassigned cell
  and rejects one that would take the total farther from $\mu_L$. Drawing among the cells that would be kept gives
  the same distribution, and the metacell stops where the paper's does: once no suitable candidate remains. (The
  authors' R package instead stops a metacell at the first candidate that crosses $\mu_L$, dropping it if it
  overshoots more than the total fell short, so more of its metacells stop short of the target; the metacells hold
  the same numbers of cells.)
- **The last metacell of a group takes the cells left over** and usually falls short of the target, as does a group
  whose cells hold less than one target in all. These few metacells set most of `library_to_target`'s spread.
- **A cell whose library alone reaches the target is a metacell of its own**, as are the last cells of a group when
  none of the cells left would bring them closer. They are counted in `singletons` and kept: the paper assigns every
  cell. (The R package also drops cells of a library above 1.5 times a metacell's, which at the default size are
  rare outliers.)
- **Negative correlations count as no affinity.** A candidate correlated with none of the metacell's cells is never
  drawn while some other candidate is; when none is correlated, the draw is uniform.
- **Each group draws from its own generator** (seeded by `--seed` and the group's name), so a group's metacells do
  not change when other groups are added or removed.
- **Memory and time are quadratic in a group's size.** The similarity matrix of a group is dense: 4 bytes per pair
  of cells, 1.6 GB for 20,000 cells. A group above `--max-group` cells is refused with a message: build within a
  finer column (cell type by donor, as the paper recommends) or raise the bound.
- **Counts, not normalised values.** Negative values are refused, and values that are not whole numbers are warned
  about: point `counts_key` at the raw counts.

Container: `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90`. Versions are
emitted on the `versions` topic.

Zhang & Zhu 2025, Library size-stabilized metacells construction enhances co-expression network analysis in
single-cell data, *PLoS Computational Biology* 21(11):e1013697,
[doi:10.1371/journal.pcbi.1013697](https://doi.org/10.1371/journal.pcbi.1013697).
