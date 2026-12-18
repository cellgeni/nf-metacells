# cellgeni/metacells/assemble

Assembles a dataset's metacells object: a copy of its counts object with the elements of other objects of the same
cells that it lacks, such as nf-sc-embedding's slim object of embeddings (obs and obsm, no var), and one obs column
per table of barcodes, which is how each method's membership becomes a column of the object. Later sources win. The
sources' step manifests are kept in `uns['nf_metacells']`.

It replaces `cellgeni/anndata/assemble` 1.1.0, which also read the raw step directories nf-metacells no longer
writes; nf-sc-embedding has a module of that name.

```nextflow
nextflow.enable.types = true
include { METACELLS_ASSEMBLE } from 'cellgeni/metacells/assemble'

METACELLS_ASSEMBLE(channel.of(record(id: 'S1.gex', adata: file('S1.gex.h5ad'), sources: [file('S1.gex.embeddings.h5ad')],
                                     obs_columns: ['pca_seacells'], obs_tables: [file('S1.gex.pca.seacells.membership.csv')],
                                     output_prefix: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | The counts object (`.h5ad` or `.zarr`), staged under `input/` |
| `sources` | List\<Path\> | Objects whose elements to add, in order; they must hold the same cells as `adata`, and the same features unless they have none |
| `obs_columns` | List\<String\>? | Names of the obs columns to write from `obs_tables`, in the same order |
| `obs_tables` | List\<Path\>? | One csv per column: first column the barcode, second the value |
| `output_prefix` | String? | Output prefix (default `id`) |

## Output record

`record(id, assembled)`, where `assembled` is `<prefix>.metacells.h5ad` (or `.zarr`).

## Options

- `ext.adata_format`: `h5ad` (default) or `zarr`.

## Behaviour worth knowing

- **obs columns are matched by barcode, not by position**, and stored as categories. Cells a table does not name
  are left empty, which is what a membership table's unassigned cells mean. A column written this way wins over
  the same column in a source.
- **Tables and sources may share a basename.** Every method writes `<id>.membership.csv`, so each table is staged
  in its own `obs<n>/` directory, and each source in its own `source<n>/`; `obs_columns` and `obs_tables` are paired
  by position, so they must be in the same order.
- **One copy of the counts object.** The output has its cells and features. Elements it already has are kept as
  they are (the X and raw X of a source are never read); sources whose cells differ, or whose features differ when
  they have any, are refused by the reader.

Container: `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` (scanpy 1.12.6,
anndata 0.13.4). Versions are emitted on the `versions` topic.
