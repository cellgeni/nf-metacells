# cellgeni/mc2

MC2 (Metacell-2) metacells from a dataset's UMI counts, with tanaylab's
[metacells](https://github.com/tanaylab/metacells) package (0.9.5). The script follows the package's vignette:
exclude genes and cells, mark lateral and noisy genes, then run MC2's divide-and-conquer pipeline. MC2 selects its
own feature genes and builds its own graph from the counts, so it takes no embedding.

```nextflow
nextflow.enable.types = true
include { MC2 } from 'cellgeni/mc2'

MC2(channel.of(record(id: 'S1.gex.counts', adata: file('S1.gex.h5ad'), counts_key: 'X', output_prefix: null,
                      meta: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | The dataset's counts object (`.h5ad` or `.zarr`, cells × genes), staged under `input/` |
| `counts_key` | String? | Element key of the UMI counts: `X` (default), `raw/X` or `layers/<name>` |
| `output_prefix` | String? | Output prefix (default `id`) |
| `meta` | Record? | Passed through unchanged; not read by the script |

## Output record

`record(id, meta, membership, summary)`:

- `<prefix>.membership.csv` — `barcode,metacell`, one row per cell in the input's order. Metacells are named
  `M<n>`; a cell MC2 excluded or called an outlier gets an empty `metacell`, which means unassigned.
- `<prefix>.mc2.json` — `n_cells`, `n_metacells`, `sizes` (min/median/max cells), `unassigned`, `excluded_cells`,
  `outliers`, `rare_cells` (cells MC2 grouped by a rare gene module), `n_genes`, `excluded_genes`, `lateral_genes`,
  `noisy_genes`, `seed`, `random_seed`, `parameters`, tool `versions`, `runtime_s` (wall seconds, reading and
  writing included), `peak_rss_mb` (this process) and `peak_rss_workers_mb` (the largest of the pile workers
  MC2 forks, which `peak_rss_mb` does not count).

## Options

`ext.args`, all optional:

| Option | Default | |
|---|---|---|
| `--metacell-size` | 48 | target cells per metacell (MC2's `target_metacell_size`) |
| `--target-umis` | 160000 | target total UMIs per metacell (`target_metacell_umis`) |
| `--min-cell-umis` | 800 | exclude cells with fewer UMIs |
| `--max-cell-umis` | 20000 | exclude cells with more UMIs (likely doublets) |
| `--max-excluded-fraction` | 0.25 | exclude cells with a larger share of their UMIs in excluded genes |
| `--excluded-genes` | `XIST`, `MALAT1`, `NEAT1`, `MT-.*` | file of genes to exclude |
| `--lateral-genes` | cell cycle, `RP[LS].*`, `MT-.*` | file of lateral genes, never selected as features |
| `--noisy-genes` | none | file of noisy genes, given more leeway before a cell is called an outlier |
| `--gene-names` | `gene_symbols` if var has it, else the var names | var column the gene lists match, or `index` |
| `--seed` | 0 | MC2 gets `random_seed` = seed + 1 |

A gene file holds one gene name or regular expression per line (`#` starts a comment). A line with `*`, `?`, `+`,
brackets, braces, `|`, `^`, `$` or `\` is a regular expression, matched against whole names; any other is a name.
Both ignore case. The files are read where they are, not staged: give paths every task can see.

The defaults for cells and excluded genes are the vignette's. The 800-UMI floor is meant for whole cells: on 10x's
PBMC multiome data (nuclei, a median of 2,500 UMIs) it left out 974 of 10,849 cells, a fifth of the naive helper T
cells. Lower `--min-cell-umis` for shallow or already filtered data (the module's tests use `--min-cell-umis 50
--target-umis 4000` on 180-UMI cells).

## Behaviour worth knowing

- **Lateral genes are mandatory in MC2** and dataset-specific. The built-in list is the 97 cell-cycle genes of
  Tirosh et al. 2016, three of them under both their old and current symbols (100 names), and ribosomal and
  mitochondrial genes by pattern. Mitochondrial genes are excluded by default, so their lateral pattern only applies
  when `--excluded-genes` keeps them. The lists match gene symbols: with Ensembl ids as var names and no
  `gene_symbols` column, give `--gene-names <column>`; the script warns when no lateral gene matched. A name that
  appears twice (made unique as `X-1`) is matched in every copy.
- **Two size targets.** MC2 aims for metacells of `--metacell-size` cells and `--target-umis` UMIs: it splits a
  candidate that reaches twice either target, and dissolves one at or below half of both (or under 12 cells) into
  its neighbours. At 10x depths the UMI target usually binds first.
- **Seed 0 is reproducible here.** MC2 reads `random_seed` 0 as "not reproducible" (its correlations then sum in
  parallel, in any order), so the script passes seed + 1. The JSON records both.
- **One partition on every CPU.** numpy picks AVX-512 kernels on the farm's Intel Xeons (Cascade Lake) and AVX2
  ones on its AMD EPYC 7713s, and they round differently. MC2's partition follows that rounding: on PBMC10K (same
  seed, same image), the Xeons gave 173 metacells and the EPYCs 176, at an ARI of 0.29, each repeated exactly on its
  own CPU model. OpenBLAS's kernels made no difference. The script therefore sets `NPY_DISABLE_CPU_FEATURES` to
  `X86_V4 AVX512_ICL AVX512_SPR` before numpy loads, which keeps numpy on its AVX2 kernels everywhere: a Xeon then
  gives the EPYCs' partition, cell for cell. Set the variable yourself (`""` lifts it) to override; the JSON records
  it under `parameters`.
- **Unassigned cells.** Cells outside the UMI bounds are excluded before MC2 runs, and the cells MC2 calls outliers
  (deviants that fit no metacell) stay out of every metacell. Both get an empty `metacell`.
- **Threads and memory.** The module sets `METACELLS_PROCESSORS_COUNT` to the task's CPUs and passes the task's
  memory as `--max-gb`, which bounds how many piles MC2 computes at once (MC2 would otherwise size them to the
  whole machine's memory).
- **AVX2.** The metacells wheels use AVX2 and FMA instructions; on a CPU without them the import fails with
  metacells' own error rather than a crash.

Container: `community.wave.seqera.io/library/python_pip_metacells_anndata_pruned:e4bbb052d68d78a2`
([environment](../../../docker/metacells/environment.yml)).
Versions are emitted on the `versions` topic.

## References

- Ben-Kiki, Bercovich, Lifshitz et al. 2022, Metacell-2: a divide-and-conquer metacell algorithm for scalable
  scRNA-seq analysis, *Genome Biology* 23:100, [doi:10.1186/s13059-022-02667-1](https://doi.org/10.1186/s13059-022-02667-1).
- Tirosh, Izar, Prakadan et al. 2016, Dissecting the multicellular ecosystem of metastatic melanoma by single-cell
  RNA-seq, *Science* 352:189, [doi:10.1126/science.aad0501](https://doi.org/10.1126/science.aad0501).
