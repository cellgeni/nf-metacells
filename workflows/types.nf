nextflow.enable.types = true

/*
 * Pipeline records (docs/architecture.md). Every channel item has a unique `id`; items of different kinds are
 * joined on `sample`. Records only grow: steps added in later phases add nullable fields.
 */

// One samplesheet row
record Sample {
    id: String
    rna: Path?
    atac: Path?
    metadata: Path?
}

// One assay of a sample, ready for the methods; id = <sample>.<assay>
record AssayState {
    id: String
    sample: String
    assay: String
    adata: Path
}

// One representation step's output for one assay; id = <sample>.<assay>.<step>
record StepOutput {
    id: String
    sample: String
    assay: String
    step: String
    output: Path
}

// The embedding the methods of a sample run on; id = <sample>.<assay>. `key` is a full element key
// (obsm/X_pca). It lives in `embedding`, the step output, or in `adata` itself when the samplesheet supplied it.
record Embedding {
    id: String
    sample: String
    assay: String
    key: String
    adata: Path
    embedding: Path?
}

// One method run on one sample; id = <sample>.<assay>.<method>. `assay` is the assay that drove membership.
record Membership {
    id: String
    sample: String
    assay: String
    method: String
    membership: Path
}

// The figures of one embedding: every method's metacells on one UMAP of its cells; id = <sample>.<assay>
record Plots {
    id: String
    sample: String
    assay: String
    plots: Set<Path>
}

// The metrics of one method run, a row per metacell; id = <sample>.<assay>.<method>
record Metrics {
    id: String
    sample: String
    assay: String
    method: String
    metrics: Path
}

// One aggregated metacell object; id = <sample>.<basis>.<method>.<assay>. `basis` is the assay the membership
// was built on, `assay` the one whose counts it summed.
record Metacells {
    id: String
    sample: String
    basis: String
    assay: String
    method: String
    metacells: Path
}

// The final object of one assay: the base object with its step outputs and a column per membership of the
// sample; id = <sample>.<assay>
record Assembled {
    id: String
    sample: String
    assay: String
    assembled: Path
}

// Files a method writes besides its membership table, published next to it
record MethodFiles {
    id: String
    sample: String
    method: String
    files: List<Path>
}
