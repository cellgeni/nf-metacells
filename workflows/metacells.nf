nextflow.enable.types = true

include { INGEST } from '../subworkflows/local/ingest'
include { REPRESENT_RNA } from '../subworkflows/local/represent_rna'
include { REPRESENT_ATAC } from '../subworkflows/local/represent_atac'
include { SEACELLS } from '../modules/cellgeni/seacells'
include { anndata } from 'plugin/nf-anndata'
include { HMETACELLS } from '../modules/cellgeni/hmetacells'
include { SCANPY_AGGREGATE } from '../modules/cellgeni/scanpy/aggregate'
include { METACELLS_ASSEMBLE } from '../modules/cellgeni/metacells/assemble'
include { METACELLS_EVALUATE } from '../modules/cellgeni/metacells/evaluate'
include { METACELLS_PLOT } from '../modules/cellgeni/metacells/plot'
include { Sample; AssayState; StepOutput; Embedding; Membership; Metrics; Metacells; Assembled;
          MethodFiles; Plots } from './types'

/*
 * Ingest every assay of each sample, compute the embedding of the sample's membership assay (the
 * --membership_assay when the sample has it, otherwise its only assay) unless --embedding_key names one in the
 * object, then run each selected method on that embedding: PCA for RNA, LSI or spectral (--atac_embedding) for ATAC.
 *
 * Both methods are 2.0 modules: the embedding step output goes in and a `barcode,metacell` table comes out,
 * beside a JSON summary. `scanpy/aggregate` then sums every assay of the sample over that one membership, so
 * paired multiome cells are pooled consistently; `--aggregate_assays membership` keeps it to the assay the
 * membership was built on. Each assay's own object is then assembled from its step outputs and the memberships
 * of its sample, unless `--assemble false`.
 */
workflow METACELLS {
    take:
    samples: Channel<Sample>
    methods: List<String>
    membership_assay: String
    cell_metadata: Path?
    barcode_delimiter: String?
    embedding_key: String?
    atac_embedding: String
    rna_counts_key: String
    atac_counts_key: String
    aggregate_assays: String
    assemble: Boolean
    plot: Boolean

    main:
    ingest = INGEST(samples, cell_metadata, barcode_delimiter)

    bases = samples.map { s -> record(sample: s.id, basis: basisAssay(s, membership_assay)) }
    basis = ingest.states.join(bases, by: 'sample').filter { st -> st.assay == st.basis }

    compute = basis.filter { _st -> !embedding_key }
    rna = REPRESENT_RNA(compute.filter { st -> st.assay == 'rna' }, rna_counts_key)
    atac = REPRESENT_ATAC(compute.filter { st -> st.assay == 'atac' }, atac_embedding, atac_counts_key)
    computed = compute.join(
        rna.embeddings.mix(atac.embeddings)
            .map { o -> record(id: "${o.sample}.${o.assay}", step: o.step, output: o.output) },
        by: 'id'
    )
    // Both methods read the embedding straight from the step output: no assembled copy stands between them
    embeddings = computed
        .map { st -> record(id: st.id, sample: st.sample, assay: st.assay, key: "obsm/X_${st.step}",
                            adata: st.adata, embedding: st.output) }
        .mix(
            basis.filter { _st -> embedding_key }
                .map { st -> record(id: st.id, sample: st.sample, assay: st.assay, key: "obsm/${embedding_key}",
                                    adata: st.adata, embedding: null) }
        )

    // The cell count goes in `meta`, from which conf/base.config sends large SEACells fits to the GPU
    seacells_in = embeddings.filter { _e -> 'seacells' in methods }
    seacells = seacells_in.join(
        SEACELLS(
            seacells_in.map { e -> record(id: e.id, adata: e.adata, embedding: e.embedding,
                                          embedding_key: e.key, output_prefix: null,
                                          meta: record(n_obs: cellCount(e.adata))) }
        ),
        by: 'id'
    )

    hmetacells_in = embeddings.filter { _e -> 'hmetacells' in methods }
    hmetacells = hmetacells_in.join(
        HMETACELLS(
            hmetacells_in.map { e -> record(id: e.id, adata: e.adata, embedding: e.embedding,
                                            embedding_key: e.key, output_prefix: null, meta: null) }
        ),
        by: 'id'
    )

    // One record per method run: `assay` is the assay its membership was built on, and the embedding it ran on
    // comes with it, since that is the space its partition is judged in
    runs = seacells
        .map { r -> record(id: "${r.id}.seacells", sample: r.sample, assay: r.assay, method: 'seacells',
                           adata: r.adata, embedding: r.embedding, key: r.key, membership: r.membership,
                           summary: r.summary) }
        .mix(
            hmetacells.map { r -> record(id: "${r.id}.hmetacells", sample: r.sample, assay: r.assay,
                                         method: 'hmetacells', adata: r.adata, embedding: r.embedding, key: r.key,
                                         membership: r.membership, summary: r.summary) }
        )

    memberships = runs.map { r -> record(id: r.id, sample: r.sample, assay: r.assay, method: r.method,
                                         membership: r.membership) }

    // Every partition is measured in the embedding its method ran on, so two methods on one sample compare
    evaluated = METACELLS_EVALUATE(
        runs.map { r -> record(id: r.id, adata: r.adata, membership: r.membership, embedding: r.embedding,
                               embedding_key: r.key, output_prefix: null) }
    ).map { e -> record(id: e.id, metrics: e.metrics, metrics_summary: e.summary) }

    evaluations = runs.join(evaluated, by: 'id')
    metrics = evaluations.map { r -> record(id: r.id, sample: r.sample, assay: r.assay, method: r.method,
                                            metrics: r.metrics) }

    // Both JSON summaries of a run, the method's and the evaluation's, published beside its membership
    extras = runs.map { r -> record(id: "${r.id}.summary", sample: r.sample, method: r.method,
                                    files: [r.summary]) }
        .mix(
            evaluations.map { r -> record(id: "${r.id}.metrics", sample: r.sample, method: r.method,
                                          files: [r.metrics_summary]) }
        )

    // One plot task per embedding draws every method's metacells on one UMAP of its cells, computed once there.
    // As for the assembly below, the memberships are collected and each embedding takes its own.
    plot_in = embeddings.filter { _e -> plot }
        .combine(memberships.collect())
        .map { e, found ->
            def mine = found.findAll { m -> m.sample == e.sample && m.assay == e.assay }
                .toSorted { a, b -> a.method <=> b.method }
            record(id: e.id, sample: e.sample, assay: e.assay, adata: e.adata, embedding: e.embedding, key: e.key,
                   memberships: mine.collect { m -> m.membership }.toList(),
                   names: mine.collect { m -> m.method }.toList())
        }
        .filter { p -> !p.names.isEmpty() }
    plots = plot_in.join(
        METACELLS_PLOT(
            plot_in.map { p -> record(id: p.id, adata: p.adata, embedding: p.embedding, embedding_key: p.key,
                                      umap: null, umap_key: null, memberships: p.memberships, names: p.names,
                                      output_prefix: null) }
        ),
        by: 'id'
    ).map { p -> record(id: p.id, sample: p.sample, assay: p.assay, plots: p.plots) }

    // One metacell object per membership and assay of the sample, so paired cells are pooled consistently.
    // `combine` has no record-keyed form -- its `by` takes tuple indices -- so the product is filtered on sample.
    targets = runs.combine(ingest.states)
        .filter { run, st -> run.sample == st.sample && (aggregate_assays == 'all' || st.assay == run.assay) }
        .map { run, st -> record(id: "${run.id}.${st.assay}", sample: run.sample, basis: run.assay,
                                 assay: st.assay, method: run.method, adata: st.adata,
                                 membership: run.membership) }

    metacells = targets.join(
        SCANPY_AGGREGATE(
            targets.map { t -> record(id: t.id, adata: t.adata, membership: t.membership,
                                      counts_key: t.assay == 'rna' ? rna_counts_key : atac_counts_key,
                                      output_prefix: null, meta: null) }
        ),
        by: 'id'
    ).map { t -> record(id: t.id, sample: t.sample, basis: t.basis, assay: t.assay, method: t.method,
                        metacells: t.metacells) }

    // The final object of an assay: its base object with that assay's step outputs written in and one obs column
    // per method run of the sample, since one membership labels the same cells in every assay of it.
    to_assemble = ingest.states.filter { _st -> assemble }
        .combine(rna.steps.mix(atac.steps).collect())
        .combine(memberships.collect())
        .map { st, steps, found ->
            def mine = found.findAll { m -> m.sample == st.sample }.toSorted { a, b -> a.method <=> b.method }
            record(id: st.id, adata: st.adata,
                   sources: steps.findAll { o -> o.sample == st.sample && o.assay == st.assay }
                       .collect { o -> o.output }.toSorted(),
                   obs_columns: mine.collect { m -> m.method },
                   obs_tables: mine.collect { m -> m.membership },
                   output_prefix: null)
        }

    assembled = ingest.states.join(METACELLS_ASSEMBLE(to_assemble), by: 'id')
        .map { st -> record(id: st.id, sample: st.sample, assay: st.assay, assembled: st.assembled) }

    emit:
    states: Channel<AssayState> = ingest.states
    written: Channel<AssayState> = ingest.written
    representations: Channel<StepOutput> = rna.steps.mix(atac.steps)
    embeddings: Channel<Embedding> = embeddings
    memberships: Channel<Membership> = memberships
    metrics: Channel<Metrics> = metrics
    metacells: Channel<Metacells> = metacells
    assembled: Channel<Assembled> = assembled
    extras: Channel<MethodFiles> = extras
    plots: Channel<Plots> = plots
}

// The cells of an AnnData object (.h5ad or .zarr), read from its metadata on the head node by nf-anndata. A stub
// run has empty placeholders for the objects it would write, so it counts none.
def cellCount(adata: Path) -> Integer? {
    if (workflow.stubRun) {
        return null
    }
    def obj = anndata(adata)
    def n = obj.n_obs
    obj.close()
    return n
}

def basisAssay(s: Sample, preferred: String) -> String {
    if (preferred == 'atac') {
        return s.atac ? 'atac' : 'rna'
    }
    return s.rna ? 'rna' : 'atac'
}

