nextflow.enable.types = true

/*
 * Pipeline records (docs/architecture.md). The embeddings come from nf-sc-embedding, whose records (DatasetRow,
 * EmbeddingRow, Master, Row, EmbeddingInput) main.nf includes from pipelines/nf-sc-embedding/workflows/types.nf. Every
 * channel item has a unique `id`; a dataset's id is nf-sc-embedding's (<name>.<modality>, or <name>.shared.<modality>
 * for the cells both modalities of a multiome dataset share), and `dir` is its folder under --outdir, which every file
 * of the dataset goes to. A shared folder holds two datasets of the same cells.
 */

// One embedding the methods can run on: a run of nf-sc-embedding on one dataset; id = <dataset>.<run>. `object` holds
// the embedding (key, an element key such as obsm/X_pca) and its 2-D layouts, the UMAP (umap_key, obsm/X_umap_pca)
// and the t-SNE (tsne_key; null where nf-sc-embedding drew none, and the figures compute one): the folder's slim
// object of embeddings, or in a shared folder the dataset's own object, which holds its counts too.
record Space {
    id: String
    dataset: String
    name: String
    modality: String
    dir: String
    run: String
    key: String
    umap_key: String?
    tsne_key: String?
    object: Path
    n_obs: Integer
}

// One method run on one space; id = <dataset>.<run>.<method>. `modality` is the modality the membership was built on.
record Membership {
    id: String
    dataset: String
    modality: String
    dir: String
    run: String
    method: String
    membership: Path
}

// The figures of one space on one layout (umap or tsne): every method's metacells on it; id = <dataset>.<run>.<layout>
record Plots {
    id: String
    dataset: String
    dir: String
    run: String
    layout: String
    plots: Set<Path>
}

// The metrics of one method run, a row per metacell; id = <dataset>.<run>.<method>
record Metrics {
    id: String
    dataset: String
    dir: String
    run: String
    method: String
    metrics: Path
}

// One aggregated metacell object: a membership summed over the counts of one dataset of the same folder;
// id = <membership id>.<modality>. `basis` is the modality the membership was built on, `modality` the one whose
// counts it summed.
record Metacells {
    id: String
    dataset: String
    dir: String
    run: String
    method: String
    basis: String
    modality: String
    metacells: Path
}

// The metacells object of one dataset (with --assemble, when its folder has memberships; else null): its counts, its
// embeddings and UMAPs, and a column per membership of its folder (<run>_<method>); id = the dataset's id
record Assembled {
    id: String
    dir: String
    assembled: Path?
}

// One row of index/datasets.csv: nf-sc-embedding's DatasetRow, but adata is the dataset's object in the result: its
// metacells object (metacells), or else its counts object, which copy publishes into the folder (null when it came
// from the embeddings sheet, whose counts objects stay where the sheet points)
record DatasetResult {
    id: String
    name: String
    modality: String
    samples: String
    dir: String
    n_obs: Integer
    n_batches: Integer
    adata: Path
    summary: Path
    copy: Path?
    metacells: Path?
}

// Files a method run writes besides its membership table, published next to it
record MethodFiles {
    id: String
    dir: String
    run: String
    method: String
    files: List<Path>
}
