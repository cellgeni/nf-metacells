# cellgeni/anndata/assemble

Assembles a base AnnData object and step outputs into one object: a copy of the base with every element of the step
outputs written into it. Step outputs can be raw step directories (`<prefix>.<step>.raw`, see
`cellgeni/scanpy/*`), slim objects or full objects; object sources contribute only the elements the base lacks.
Later sources win. `obs_columns`/`obs_tables` write one more obs column per table of barcodes, which is how a
method's membership becomes a column of the object. The step manifests are kept in `uns['nf_metacells']`.

```nextflow
nextflow.enable.types = true
include { ANNDATA_ASSEMBLE } from 'cellgeni/anndata/assemble'

ANNDATA_ASSEMBLE(channel.of(record(id: 'S1.rna', adata: file('S1.h5ad'), sources: [file('S1.rna.pca.raw')], output_prefix: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | Base AnnData object (`.h5ad` or `.zarr`), staged under `input/` |
| `sources` | List\<Path\> | Step outputs to add, in order; they must hold the same cells and features as the base |
| `obs_columns` | List\<String\>? | Names of the obs columns to write from `obs_tables`, in the same order |
| `obs_tables` | List\<Path\>? | One csv per column: first column the barcode, second the value |
| `output_prefix` | String? | Output prefix (default `id`) |

## Output record

`record(id, assembled)`, where `assembled` is `<prefix>.assemble.h5ad` (or `.zarr`).

## Options

- `ext.adata_format`: `h5ad` (default) or `zarr`.

## Behaviour worth knowing

- **obs columns are matched by barcode, not by position**, and stored as categories. Cells a table does not name
  are left empty, which is what a membership table's unassigned cells mean. A column written this way wins over
  the same column in a source.
- **Tables may share a basename.** Every method writes `<id>.membership.csv`, so each table is staged in its own
  `obs<n>/` directory; `obs_columns` and `obs_tables` are paired by position, so they must be in the same order.
- **One copy of the base.** The output is the base object plus the new elements, so it has the base's cells and
  features; sources whose cells or features differ are refused by the reader.

Container: `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` (scanpy 1.12.6,
anndata 0.13.4). Versions are emitted on the `versions` topic.
