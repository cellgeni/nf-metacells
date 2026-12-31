nextflow.enable.types = true

include { SEACELLS } from '../modules/cellgeni/seacells'
include { HMETACELLS } from '../modules/cellgeni/hmetacells'
include { SUPERCELL } from '../modules/cellgeni/supercell'
include { MC2 } from '../modules/cellgeni/mc2'
include { EPICAROUSEL } from '../modules/cellgeni/epicarousel'
include { LSMETACELL } from '../modules/cellgeni/lsmetacell'
include { METAQ } from '../modules/cellgeni/metaq'
include { SCANPY_AGGREGATE } from '../modules/cellgeni/scanpy/aggregate'
include { METACELLS_ASSEMBLE } from '../modules/cellgeni/metacells/assemble'
include { METACELLS_EVALUATE } from '../modules/cellgeni/metacells/evaluate'
include { METACELLS_PLOT } from '../modules/cellgeni/metacells/plot'
include { DatasetRow; EmbeddingRow; Master } from '../pipelines/nf-sc-embedding/workflows/types'
include { Space; Membership; Metrics; Metacells; Assembled; MethodFiles; Plots } from './types'

/*
 * Metacells from nf-sc-embedding's embeddings and from the datasets' counts. Every run of a dataset is a space the
 * embedding methods (SEACells, hmetacells, SuperCell) run on; the counts methods (MC2, EpiCarousel, LSMetacell, MetaQ)
 * run on a dataset's counts object instead, as the run <modality>_counts (gex_counts, atac_counts; nf-sc-embedding's
 * run names are unique across modalities, and so are these). Both run on the datasets of each name's
 * --membership_modality (every dataset with `all`, and a name's other modality when it has none of that one), each
 * counts method on those of the modalities it takes. Each method writes a `barcode,metacell` table and a JSON summary,
 * which METACELLS_EVALUATE measures in a space and METACELLS_PLOT draws on that space's UMAP and t-SNE: the space the
 * method ran on, or for a counts method its dataset's reference space, its first run in the runs listing (a dataset
 * with no run of its own takes its folder's first).
 *
 *   STEP 1   spaces               one per run of a dataset, with the object that holds its embedding and layouts
 *   STEP 2   SEACELLS, HMETACELLS, one membership per basis space and embedding method, and per basis dataset and
 *            SUPERCELL; MC2,      counts method
 *            EPICAROUSEL,
 *            LSMETACELL, METAQ
 *   STEP 3   METACELLS_EVALUATE   per membership; METACELLS_PLOT per space and layout, every method on one figure
 *   STEP 4   SCANPY_AGGREGATE     each membership summed over the counts of every dataset of its folder (a shared
 *                                 folder holds both modalities of the same cells), as --aggregate_modalities says
 *   STEP 5   METACELLS_ASSEMBLE   per dataset, with --assemble: its counts, its embeddings and one column per
 *                                 membership of its folder
 *
 * Engines: each method's requested engine (cpu, gpu or auto) is resolved here into meta.engine, which
 * conf/modules.config turns into an accelerator. Under auto, SEACells runs on a GPU from
 * --seacells_gpu_cells (seacellsEngine), hmetacells and MetaQ always do and the aggregation never does. SuperCell,
 * MC2, EpiCarousel and LSMetacell run on the CPU only.
 */
workflow METACELLS {
    take:
    datasets: Channel<DatasetRow>          // nf-sc-embedding's datasets: each counts object and its folder
    embeddings: Channel<EmbeddingRow>      // its runs: each embedding's obsm keys
    masters: Channel<Master>               // its folders: each one's slim object of embeddings (null when shared)
    run_names: Channel<String>             // its run names, in the order of the runs listing (runs.csv)
    methods: List<String>                  // seacells, hmetacells, supercell, mc2, epicarousel, lsmetacell, metaq
    membership_modality: String            // gex, atac or all
    engines: Map<String, String>           // the requested engine: seacells, hmetacells, metaq, aggregate
    sizing: Map<String, Integer>           // n_metacells (0: by metacell_size), metacell_size, gpu_cells
    counts_keys: Map<String, String>       // the counts element per modality
    aggregate_modalities: String           // all, membership or none
    assemble: Boolean
    layouts: List<String>                  // the layouts the figures draw on: umap, tsne; none without figures

    main:
    // STEP 1: the spaces. Each run is joined to its dataset (by dataset id) and to its folder (by dir): the folder's
    // slim object holds the embedding, or in a shared folder, which has none, the dataset's own object does.
    // nf-sc-embedding 0.1.1 draws no t-SNE, so METACELLS_PLOT computes one.
    spaces = embeddings
        .map { e -> record(id: e.id, dataset: e.dataset, modality: e.modality, dir: e.dir, run: unreserved(e.run),
                           key: "obsm/${e.key}", umap_key: e.umap_key ? "obsm/${e.umap_key}" : null,
                           tsne_key: null) }
        .join(datasets.map { d -> record(dataset: d.id, name: d.name, adata: d.adata, n_obs: d.n_obs) },
              by: 'dataset')
        .join(masters.map { m -> record(dir: m.dir, slim: m.embeddings) }, by: 'dir')
        .map { s -> record(id: s.id, dataset: s.dataset, name: s.name, modality: s.modality, dir: s.dir, run: s.run,
                           key: s.key, umap_key: s.umap_key, tsne_key: s.tsne_key, object: s.slim ?: s.adata,
                           n_obs: s.n_obs) }

    // The spaces the embedding methods run on: those of the membership modality at once; another modality's once every
    // dataset is known, and only for a name with no dataset of the membership modality. Every dataset maps to a value,
    // so the collected list is never empty. The counts methods take the datasets by the same rule.
    preferred = spaces.filter { s -> membership_modality == 'all' || s.modality == membership_modality }
    covered = datasets.map { d -> d.modality == membership_modality ? d.name : '' }.collect()
    fallback = spaces.filter { s -> membership_modality != 'all' && s.modality != membership_modality }
        .combine(covered)
        .filter { s, names -> !names.contains(s.name) }
        .map { s, _names -> s }
    basis = preferred.mix(fallback)
    counts_basis = datasets.filter { d -> membership_modality == 'all' || d.modality == membership_modality }
        .mix(
            datasets.filter { d -> membership_modality != 'all' && d.modality != membership_modality }
                .combine(covered)
                .filter { d, names -> !names.contains(d.name) }
                .map { d, _names -> d }
        )

    // STEP 2: the embedding methods, one task per basis space. meta holds what the config reads: the engine, and for
    // SEACells the cell count, from which it sizes the task.
    seacells = SEACELLS(
        basis.filter { _s -> 'seacells' in methods }.map { s ->
            record(id: s.id, adata: s.object, embedding: null, embedding_key: s.key, output_prefix: null,
                   meta: record(engine: seacellsEngine(engines.seacells, s.n_obs, sizing), n_obs: s.n_obs))
        }
    )
    hmetacells = HMETACELLS(
        basis.filter { _s -> 'hmetacells' in methods }.map { s ->
            record(id: s.id, adata: s.object, embedding: null, embedding_key: s.key, output_prefix: null,
                   meta: record(engine: engines.hmetacells == 'auto' ? 'gpu' : engines.hmetacells))
        }
    )
    supercell = SUPERCELL(
        basis.filter { _s -> 'supercell' in methods }.map { s ->
            record(id: s.id, adata: s.object, embedding: null, embedding_key: s.key, output_prefix: null,
                   meta: record(n_obs: s.n_obs))
        }
    )

    // The counts methods, one task per basis dataset of a modality the method takes (countsMethods), on the dataset's
    // counts object: its counts element is the modality's counts key. A task's id is <dataset>.<modality>_counts, a
    // membership's <dataset>.<modality>_counts.<method>.
    counts_in = counts_basis.flatMap { d ->
        countsMethods().findAll { m -> m in methods && d.modality in countsModalities(m) }.collect { m ->
            record(id: "${d.id}.${d.modality}_counts.${m}", task: "${d.id}.${d.modality}_counts", method: m,
                   dataset: d.id, modality: d.modality, dir: d.dir, run: "${d.modality}_counts", adata: d.adata,
                   n_obs: d.n_obs)
        }
    }
    // A requested counts method that takes none of the basis datasets' modalities only gets a warning
    counts_in.map { c -> c.method }.toList().map { found -> warnUnplaced(methods, found) }
    mc2 = MC2(
        counts_in.filter { c -> c.method == 'mc2' }.map { c ->
            record(id: c.task, adata: c.adata, counts_key: counts_keys[c.modality], output_prefix: null, meta: null)
        }
    )
    epicarousel = EPICAROUSEL(
        counts_in.filter { c -> c.method == 'epicarousel' }.map { c ->
            record(id: c.task, adata: c.adata, counts_key: counts_keys[c.modality], output_prefix: null, meta: null)
        }
    )
    lsmetacell = LSMETACELL(
        counts_in.filter { c -> c.method == 'lsmetacell' }.map { c ->
            record(id: c.task, adata: c.adata, counts_key: counts_keys[c.modality], output_prefix: null, meta: null)
        }
    )
    metaq = METAQ(
        counts_in.filter { c -> c.method == 'metaq' }.map { c ->
            record(id: c.task, adata: c.adata, counts_key: counts_keys[c.modality], output_prefix: null,
                   meta: record(engine: engines.metaq == 'auto' ? 'gpu' : engines.metaq, modality: c.modality,
                                n_obs: c.n_obs))
        }
    )

    // runs: one per embedding method run, its outputs on its space (in which its partition is judged), joined by the
    // space's id; id = <space>.<method>. space_run and space_dataset name the space it is drawn in, here its own.
    runs = seacells.map { o -> record(space: o.id, method: 'seacells', membership: o.membership, summary: o.summary) }
        .mix(hmetacells.map { o -> record(space: o.id, method: 'hmetacells', membership: o.membership,
                                          summary: o.summary) })
        .mix(supercell.map { o -> record(space: o.id, method: 'supercell', membership: o.membership,
                                         summary: o.summary) })
        .join(basis.map { s -> record(space: s.id, dataset: s.dataset, modality: s.modality, dir: s.dir, run: s.run,
                                      object: s.object, key: s.key, umap_key: s.umap_key, tsne_key: s.tsne_key) },
              by: 'space')
        .map { r -> record(id: "${r.space}.${r.method}", space: r.space, space_run: r.run, space_dataset: r.dataset,
                           dataset: r.dataset, modality: r.modality, dir: r.dir, run: r.run, method: r.method,
                           object: r.object, key: r.key, umap_key: r.umap_key, tsne_key: r.tsne_key,
                           membership: r.membership, summary: r.summary) }

    // The space each counts membership is measured and drawn in (referenceSpace), chosen once every space is known.
    // placed: one per counts task with such a space, so the figures know how many memberships each space gets.
    listing = spaces.toList().map { all -> record(spaces: all) }
        .combine(run_names.toList())
        .map { l, names -> record(spaces: l.spaces, order: names) }
    placed = counts_in.combine(listing)
        .map { c, l -> record(id: c.id, ref: referenceSpace(c.dataset, c.dir, l.spaces, l.order)) }
        .filter { p -> p.ref != null || warnUnscored(p.id) }
        .map { p -> record(id: p.id, space: p.ref.id, space_run: p.ref.run, space_dataset: p.ref.dataset,
                           object: p.ref.object, key: p.ref.key, umap_key: p.ref.umap_key, tsne_key: p.ref.tsne_key) }
    counts_runs = mc2.map { o -> record(id: "${o.id}.mc2", membership: o.membership, summary: o.summary) }
        .mix(epicarousel.map { o -> record(id: "${o.id}.epicarousel", membership: o.membership, summary: o.summary) })
        .mix(lsmetacell.map { o -> record(id: "${o.id}.lsmetacell", membership: o.membership, summary: o.summary) })
        .mix(metaq.map { o -> record(id: "${o.id}.metaq", membership: o.membership, summary: o.summary) })
        .join(counts_in.map { c -> record(id: c.id, dataset: c.dataset, modality: c.modality, dir: c.dir, run: c.run,
                                          method: c.method) },
              by: 'id')

    // Every membership; and each one with the space it is measured and drawn in (scored)
    built = runs.map { r -> record(id: r.id, dataset: r.dataset, modality: r.modality, dir: r.dir, run: r.run,
                                   method: r.method, membership: r.membership) }
        .mix(counts_runs.map { r -> record(id: r.id, dataset: r.dataset, modality: r.modality, dir: r.dir,
                                           run: r.run, method: r.method, membership: r.membership) })
    scored = runs.mix(
        counts_runs.join(placed, by: 'id')
            .map { r -> record(id: r.id, space: r.space, space_run: r.space_run, space_dataset: r.space_dataset,
                               dataset: r.dataset, modality: r.modality, dir: r.dir, run: r.run, method: r.method,
                               object: r.object, key: r.key, umap_key: r.umap_key, tsne_key: r.tsne_key,
                               membership: r.membership, summary: r.summary) }
    )
    memberships = built

    // STEP 3: every partition measured in its space
    evaluations = scored.join(
        METACELLS_EVALUATE(
            scored.map { r -> record(id: r.id, adata: r.object, membership: r.membership, embedding: null,
                                     embedding_key: r.key, output_prefix: null) }
        ).map { e -> record(id: e.id, metrics: e.metrics, metrics_summary: e.summary) },
        by: 'id'
    )
    metrics = evaluations.map { r -> record(id: r.id, dataset: r.dataset, dir: r.dir, run: r.run, method: r.method,
                                            metrics: r.metrics) }

    // Both JSON summaries of a run, the method's and the evaluation's, published beside its membership
    extras = evaluations.map { r -> record(id: r.id, dir: r.dir, run: r.run, method: r.method,
                                           files: [r.summary, r.metrics_summary]) }

    // One figure set per space and layout: every method's metacells on the space's UMAP or t-SNE (nf-sc-embedding's;
    // one is computed from the embedding when it has none). A space is drawn as soon as all its memberships are in:
    // one per embedding method on a basis space, and the counts memberships placed on it. Each is named by its method,
    // or by <run>_<method> where two of one method share a space (a dataset without runs, on its folder's).
    expected = basis.flatMap { s -> methods.findAll { m -> m in embeddingMethods() }.collect { _m -> s.id } }
        .mix(placed.map { p -> p.space })
        .toList()
    plot_in = scored.filter { _r -> !layouts.isEmpty() }
        .combine(expected)
        .map { r, ids -> tuple(r.space, ids.findAll { i -> i == r.space }.size(), r) }
        .groupBy()
        .flatMap { group ->
            def mine = group[1].toSorted { a, b -> a.method <=> b.method ?: a.run <=> b.run }
            def first = mine[0]
            def names = mine.collect { r ->
                mine.findAll { o -> o.method == r.method }.size() > 1 ? "${r.run}_${r.method}" : r.method
            }.toList()
            layouts.collect { layout ->
                record(id: "${group[0]}.${layout}", dataset: first.space_dataset, dir: first.dir, run: first.space_run,
                       layout: layout, object: first.object, key: first.key,
                       coords_key: layout == 'tsne' ? first.tsne_key : first.umap_key,
                       memberships: mine.collect { r -> r.membership }.toList(), names: names)
            }
        }
    plots = plot_in.join(
        METACELLS_PLOT(
            plot_in.map { p -> record(id: p.id, adata: p.object, embedding: null, embedding_key: p.key,
                                      layout: p.layout, coords: p.coords_key ? p.object : null,
                                      coords_key: p.coords_key, memberships: p.memberships, names: p.names,
                                      output_prefix: p.run) }
        ),
        by: 'id'
    ).map { p -> record(id: p.id, dataset: p.dataset, dir: p.dir, run: p.run, layout: p.layout, plots: p.plots) }

    // STEP 4: each membership summed over every dataset of its folder (with --aggregate_modalities membership, over
    // its own dataset only). `combine` has no record-keyed form, so the product is filtered on the folder.
    targets = built.filter { _r -> aggregate_modalities != 'none' }
        .combine(datasets)
        .filter { r, d -> r.dir == d.dir && (aggregate_modalities == 'all' || d.id == r.dataset) }
        .map { r, d -> record(id: "${r.id}.${d.modality}", dataset: d.id, dir: r.dir, run: r.run, method: r.method,
                              basis: r.modality, modality: d.modality, adata: d.adata, membership: r.membership) }
    metacells = targets.join(
        SCANPY_AGGREGATE(
            targets.map { t -> record(id: t.id, adata: t.adata, membership: t.membership,
                                      counts_key: counts_keys[t.modality], output_prefix: null,
                                      meta: record(engine: engines.aggregate == 'auto' ? 'cpu' : engines.aggregate)) }
        ).map { o -> record(id: o.id, metacells: o.metacells) },
        by: 'id'
    ).map { t -> record(id: t.id, dataset: t.dataset, dir: t.dir, run: t.run, method: t.method, basis: t.basis,
                        modality: t.modality, metacells: t.metacells) }

    // STEP 5: the metacells object of every dataset with memberships in its folder: its counts object, the folder's
    // slim object (none in a shared folder, whose dataset objects hold their embeddings) and one obs column per
    // membership of the folder, <run>_<method>. Memberships label cells, so a shared folder's two datasets get the
    // same columns. The memberships are gathered once they are all in (toList: an empty list when there are none, so
    // every dataset still comes out, without an object).
    folders = datasets.map { d -> record(id: d.id, dir: d.dir, adata: d.adata) }
        .join(masters.map { m -> record(dir: m.dir, slim: m.embeddings) }, by: 'dir')
        .combine(memberships.toList())
        .map { d, found ->
            def mine = found.findAll { m -> m.dir == d.dir }.toSorted { m -> "${m.run}_${m.method}" }
            record(id: d.id, dir: d.dir, adata: d.adata, slim: d.slim, assemble: assemble && !mine.isEmpty(),
                   columns: mine.collect { m -> "${m.run}_${m.method}" }.toList(),
                   tables: mine.collect { m -> m.membership }.toList())
        }
    to_assemble = folders.filter { d -> d.assemble }
    assembled = to_assemble.join(
        METACELLS_ASSEMBLE(
            to_assemble.map { d -> record(id: d.id, adata: d.adata, sources: d.slim ? [d.slim] : [],
                                          obs_columns: d.columns, obs_tables: d.tables, output_prefix: null) }
        ),
        by: 'id'
    ).map { a -> record(id: a.id, dir: a.dir, assembled: a.assembled) }
        .mix(folders.filter { d -> !d.assemble }.map { d -> record(id: d.id, dir: d.dir, assembled: null) })

    emit:
    spaces: Channel<Space> = spaces
    memberships: Channel<Membership> = memberships
    metrics: Channel<Metrics> = metrics
    method_files: Channel<MethodFiles> = extras
    plots: Channel<Plots> = plots
    metacells: Channel<Metacells> = metacells
    assembled: Channel<Assembled> = assembled  // one per dataset, its object null when it has none
}

// SEACells' engine: as requested, or under auto the GPU from --seacells_gpu_cells. An iteration costs cells x
// metacells², so a fit's size is the cell count that costs as much at 75 cells per metacell; from
// --seacells_gpu_cells such cells (default 100,000), a CPU fit would take more than about 4 h.
def seacellsEngine(requested: String, n_obs: Integer, sizing: Map<String, Integer>) -> String {
    if (requested != 'auto') {
        return requested
    }
    def n = n_obs * 1.0
    def k = sizing.n_metacells > 0 ? sizing.n_metacells * 1.0 : n / sizing.metacell_size
    def g = sizing.gpu_cells * 1.0
    return n * k * k * 75 * 75 >= g * g * g ? 'gpu' : 'cpu'
}

// The embedding methods, which run on a space
def embeddingMethods() -> List<String> {
    return ['seacells', 'hmetacells', 'supercell']
}

// The counts methods, which run on a dataset's counts
def countsMethods() -> List<String> {
    return ['mc2', 'epicarousel', 'lsmetacell', 'metaq']
}

// The modalities a counts method takes
def countsModalities(method: String) -> List<String> {
    return method == 'metaq' ? ['gex', 'atac'] : (method == 'epicarousel' ? ['atac'] : ['gex'])
}

// A run name, refused when it is one the counts methods' memberships take
def unreserved(run: String) -> String {
    if (run in ['gex_counts', 'atac_counts']) {
        error("Run name ${run} is reserved for the memberships built from a dataset's counts: " +
              "rename it in the runs sheet")
    }
    return run
}

// The space a counts membership is measured and drawn in: its dataset's first run in the runs listing (runs.csv
// order; a run missing from it goes last, ties by name), or for a dataset with no run of its own, its folder's first;
// null when its folder has none
def referenceSpace(dataset: String, dir: String, spaces: List<Space>, order: List<String>) -> Record? {
    def own = spaces.findAll { s -> s.dataset == dataset }
    def pool = own ?: spaces.findAll { s -> s.dir == dir }
    return pool ? pool.toSorted { a, b -> runRank(a.run, order) <=> runRank(b.run, order) ?: a.run <=> b.run }[0] : null
}

// A run's place in the runs listing, or after every listed run when it is missing
def runRank(run: String, order: List<String>) -> Integer {
    return order.indexOf(run) < 0 ? order.size() : order.indexOf(run)
}

// Warns of each requested counts method that took no dataset (found: the methods of the counts tasks)
def warnUnplaced(methods: List<String>, found: List<String>) -> List<String> {
    def unplaced = methods.findAll { m -> m in countsMethods() && !(m in found) }.toList()
    unplaced.each { m ->
        log.warn("${m} takes ${countsModalities(m).join(' or ')} counts, and no dataset of --membership_modality " +
                 "has them: it does not run")
    }
    return unplaced
}

// Warns that a counts membership has no space to be measured and drawn in, and returns false
def warnUnscored(id: String) -> Boolean {
    log.warn("${id}: its folder has no embedding, so it is neither measured nor drawn")
    return false
}
