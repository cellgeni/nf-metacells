---
title: MetaQ
parent: Metacell construction
grand_parent: Methods
nav_order: 6
---

# MetaQ
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K figure when it is
implemented.

MetaQ learns metacells as the codebook of a quantised autoencoder: each cell is assigned to its nearest codebook
entry, and each entry has to reconstruct the cells assigned to it. It trains on mini-batches, so its time grows
linearly with the cells and its memory stays flat, and it handles RNA, ATAC and protein counts, alone or paired.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | counts of RNA, ATAC or ADT, or a pair of them (RNA + ATAC, RNA + ADT); MetaQ learns its own embedding |
| Tools | [MetaQ](https://github.com/XLearning-SCU/MetaQ) (PyTorch) |
| Output | a membership; paired data give one membership for both modalities |

## How it works

1. **Encoder.** A neural network maps each cell's normalised counts to a low-dimensional code.
2. **Quantisation.** A codebook holds one learnable vector per metacell; each cell takes the entry nearest its code.
3. **Decoder.** The entry, decoded, must reconstruct the counts of every cell assigned to it, under a negative
   binomial likelihood for RNA and protein and a Poisson likelihood for ATAC. Training the encoder, the codebook and
   the decoder together pulls cells of one state onto one entry.
4. **Balance.** Entries are adjusted by how many cells use them, so the codebook does not collapse onto a few
   metacells.

- **The embedding is MetaQ's own:** like [MC2](mc2.md), it would run on a dataset's counts, not on
  nf-sc-embedding's embeddings.
- **Paired modalities:** trained on both modalities of the same cells, MetaQ gives one membership for both, as the
  pipeline's [modality pooling](../aggregation/modalities.md) expects of multiome metacells.

## References

- Li, Li, Lin et al. 2025, MetaQ: fast, scalable and accurate metacell inference via single-cell quantization,
  *Nature Communications* 16:1205, [doi:10.1038/s41467-025-56424-6](https://doi.org/10.1038/s41467-025-56424-6).
