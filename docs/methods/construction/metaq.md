---
title: MetaQ
parent: Metacell construction
grand_parent: Methods
nav_order: 6
---

# MetaQ
{: .no_toc }

MetaQ learns metacells as the codebook of a quantised autoencoder: each cell is assigned to its nearest codebook
entry, and each entry has to reconstruct the counts of the cells assigned to it. It trains on mini-batches, so its
time grows linearly with the cells, and it handles RNA, ATAC and protein counts, alone or paired.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods metaq` |
|---|---|
| Input | a dataset's raw counts, RNA or ATAC; MetaQ learns its own embedding of them |
| CPU | [MetaQ](https://github.com/XLearning-SCU/MetaQ) (commit 9289d5d, its code vendored in the module) on PyTorch 2.6 |
| GPU | the same training on CUDA: PyTorch 2.6 built for CUDA 12.4 |
| Output | `metacells/<modality>_counts.metaq/<dataset>.<modality>_counts.membership.csv` (every cell in a metacell, named `MetaQ-<entry>`), `<dataset>.<modality>_counts.metaq.json` (sizes, training, device); MetaQ's own metacells average the counts, the pipeline sums them |
| Deterministic | given the seed, the device and, on the CPU, the number of threads; on the CPU, MetaQ's own partition |

## How it works

Let $$x_i$$ be cell $$i$$'s counts, $$s_i$$ its total count divided by $$10^4$$, and $$k$$ the number of metacells.

1. **Features.** Normalise each cell to $$10^4$$ counts and take log1p. Keep, for RNA, the 3,000 most variable genes
   when there are more than 5,000 (every gene otherwise), and for ATAC the 30,000 most variable peaks. Scale each
   feature to zero mean and unit variance, clipped at 10. The network reads the scaled values; its likelihoods score
   the raw counts of the same features.
2. **Encoder.** A fully connected network (512, 128 and 32 units, with batch normalisation and ReLU) maps each
   cell to a 32-dimensional embedding $$e_i$$.
3. **Quantisation.** A codebook holds $$k$$ learnable vectors $$c_1, \dots, c_k$$; each cell takes the entry most
   similar to its embedding,

   $$\hat e_i = c_{j(i)}, \qquad j(i) = \arg\max_j \cos(e_i, c_j).$$

4. **Two reconstructions.** One decoder rebuilds the counts from the cell's own embedding, a second from its entry:
   a negative binomial likelihood for RNA (mean $$s_i \exp(W_\mu d_i)$$ and a dispersion, from a 128–512 network
   $$d_i$$), a Poisson likelihood for ATAC (mean $$s_i \exp(W_\lambda e_i)$$). The loss adds both negative
   log-likelihoods and a codebook term,

   $$L = L(x \mid e) + L(x \mid \hat e) + \frac{1}{n} \sum_i \lVert \hat e_i - \mathrm{sg}[e_i] \rVert^2,$$

   where $$\mathrm{sg}$$ stops the gradient. The choice of entry is discrete, so the encoder learns from its own
   reconstruction only, and the codebook from the reconstruction of its cells and from the last term, which pulls
   each entry towards its cells' embeddings. An entry ends up where one decoded profile explains its cells' counts.
5. **Balance.** Each mini-batch updates an exponential moving average of how many cells each entry takes. Entries
   that take almost none are pulled towards cells that no entry describes well, and entries that take many towards
   cells at their median similarity, so that some of their cells move to other entries. Without this, a few entries
   would take most cells and the rest would never be trained.
6. **Training.** AdamW (learning rate $$10^{-3}$$, weight decay $$10^{-2}$$) for up to 300 epochs of mini-batches of
   512 cells (4,096 above 1,000 metacells), stopping early once the entries' reconstruction loss and the codebook
   loss have changed by less than $$10^{-5}$$ for 10 epochs in a row.
7. **Assignment.** Each cell joins the metacell of its entry. Entries no cell takes are not metacells, so a run can
   return fewer than $$k$$.

- **Cost.** An epoch passes every cell through the network once, so the time grows linearly with the cells; the
  quantisation compares each cell with $$k$$ entries of 32 numbers, which stays small. The GPU holds the model and
  one mini-batch, but this in-memory path keeps the selected features of every cell, as dense matrices, in host memory:
  about 1.2 GB per 100,000 cells and copy for RNA, 12 GB for ATAC. On PBMC10K's RNA (10,849 cells, 145 metacells,
  300 epochs), training took 37 min on 4 CPU threads and 54 min on 8 (1.7 GB), and 1.6 min on an A100 (2.3 GB of
  host memory, 0.4 GB on the GPU).
- **The embedding is MetaQ's own:** like [MC2](mc2.md), it runs on a dataset's counts, not on nf-sc-embedding's
  embeddings.
- **Paired modalities:** trained on both modalities of the same cells, MetaQ concatenates their embeddings and
  quantises them together, giving one membership for both, as the pipeline's
  [modality pooling](../aggregation/modalities.md) expects of multiome metacells. The module runs one modality for
  now.

## In the pipeline

MetaQ runs once per dataset of `--membership_modality`, gex or atac, on its counts object (`--gex_counts_key`,
`--atac_counts_key`), under the run `gex_counts` or `atac_counts` (`metacells/gex_counts.metaq/`). In a multiome
folder with `--membership_modality all`, it trains on each modality apart: two memberships of the same cells. The
dataset's modality picks the likelihood: gex counts train as RNA, atac counts as ATAC. Its metacells are measured and
drawn in the dataset's first embedding, its first run in `runs.csv`.

| Parameter | Default | |
|---|---|---|
| `metacell_size` | 75 | cells per metacell: $$k = \mathrm{round}(n / 75)$$, at least 2 |
| `metaq_train_epoch` | 300 | maximum epochs |
| `metaq_batch_size` | 512 | cells per mini-batch (4,096 above 1,000 metacells, as MetaQ does) |
| `metaq_engine` | `auto` | `cpu`, `gpu`, or `auto`: the GPU |
| `seed` | 0 | the network's initial weights, the codebook, the mini-batches and the entry updates |

The task always gets 4 CPUs, as the CPU partition depends on the thread count (below).

Where the module differs from MetaQ's own code:

- **Its own driver.** MetaQ's model, training and preprocessing code is vendored unchanged; the module's
  `metaq_membership.py` replaces MetaQ's command line, which fails under anndata 0.13 (it passes `AnnData(dtype=)`,
  since removed), and whose PyPI release pins PyTorch 2.1.1, built for no Python later than 3.11. The driver
  seeds, preprocesses, batches and trains as the command line does, so a seeded CPU run gives MetaQ's partition:
  on PBMC10K, at 8 threads each, the same 145 metacells (adjusted Rand index 1).
- **Counts from any element.** The counts are read from `X`, `raw/X` or a layer, rather than only `X`.
- **Small datasets.** MetaQ drops incomplete mini-batches, so with fewer cells than a batch (512) it trains on
  nothing and fails; the module shrinks the batch to the cells. MetaQ also needs at least two codebook entries.
- **Membership only.** MetaQ's averaged metacell objects, figures and pairwise compactness and separation are
  skipped: the pipeline sums the counts and scores the metacells itself. Cells keep their barcodes (MetaQ renumbers
  them), and metacells are named `MetaQ-<entry>`.
- **Partitions depend on the device and the threads.** Training is sensitive to the order in which sums are taken.
  On CUDA, PyTorch also draws from other random streams, so the GPU's partition differs from the CPU's; two runs on
  one A100 gave the same one, but PyTorch does not promise it. On the CPU, the number of threads changes the order
  of the sums: on PBMC10K, 4 and 8 threads gave different partitions (adjusted Rand index 0.08). The module uses its
  task's CPUs, so a rerun reproduces a partition only with the same `cpus`: the pipeline fixes them at 4.

## On PBMC10K

MetaQ at the defaults on each modality's counts, on the CPU: on the gex counts, measured and drawn on the gex PCA;
on the atac counts, on the atac LSI.

{% include pbmc10k.md run="pca" methods="metaq" %}

{% include pbmc10k.md run="lsi" methods="metaq" %}

Both fits ran all 300 epochs on 4 CPUs: 99 minutes on the gex counts (3,000 highly variable genes, 1.7 GB of peak
memory) and 133 minutes on the atac counts (30,000 peaks, 7.2 GB). The same gex training took 37 minutes in an earlier
measurement ([Cost](#how-it-works)): CPU times vary with the node's load. `--engine auto` trains on a GPU instead. On
the gex counts all 145 codebook entries hold cells, half of them 29 to 96 cells around a median of 64, but the tails
are long: one entry holds a single cell, and the largest, 392 cells, is 45% memory B cells and 41% classical
monocytes. The median purity is 0.69, the lowest on the gex PCA, with 32 metacells below 0.5. Rare types lead almost
no metacell: the 28 HSC/MPP cells spread over 20 metacells, and the 114 DC2 cells over 11, at most 82 of them in one
of 232 cells, mostly classical monocytes; only the pDCs lead one. On the atac counts 15 of the 145 entries stay empty,
and one takes 2,477 cells: 2,162 of the 2,579 classical monocytes and 285 of the 354 non-classical ones. The two
partitions of the same cells barely agree (adjusted Rand index 0.09).

## References

- Li, Li, Lin et al. 2025, MetaQ: fast, scalable and accurate metacell inference via single-cell quantization,
  *Nature Communications* 16:1205, [doi:10.1038/s41467-025-56424-6](https://doi.org/10.1038/s41467-025-56424-6).
- van den Oord, Vinyals & Kavukcuoglu 2017, Neural discrete representation learning, *Advances in Neural Information
  Processing Systems* 30, [doi:10.48550/arXiv.1711.00937](https://doi.org/10.48550/arXiv.1711.00937).
- Eraslan, Simon, Mircea et al. 2019, Single-cell RNA-seq denoising using a deep count autoencoder, *Nature
  Communications* 10:390, [doi:10.1038/s41467-018-07931-2](https://doi.org/10.1038/s41467-018-07931-2).
- Source: [`metaq_membership.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metaq/resources/usr/bin/metaq_membership.py)
  (the driver); [MetaQ](https://github.com/XLearning-SCU/MetaQ), commit 9289d5d.
