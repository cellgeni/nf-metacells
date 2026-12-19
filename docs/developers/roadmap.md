---
title: Roadmap
parent: Developers
nav_order: 4
---

# Roadmap

What exists and what comes next. Each phase that adds a method or a step delivers its page under
[Methods](../methods/index.md), with its PBMC10K section.

| Phase | Scope | State |
|---|---|---|
| 0 | Legacy close-out (seacells 1.1.0, tag 0.1.0), Nextflow 26.10.7, test data, spikes, CI | done |
| 1 | adata-cli ingestion (`adata/convert`, `adata/attachobs`) | done; moved to nf-sc-embedding in phase 6 |
| 2 | Typed pipeline skeleton, nf-schema, output block | done |
| 3 | Containers, GPU plumbing, shared I/O helper | done: CPU images from Seqera Containers (Wave), CUDA images on quay.io |
| 4 | Representation modules (CPU + GPU) | done; moved to nf-sc-embedding in phase 6 |
| 5 | SEACells/hmetacells 2.0, aggregate, evaluate, assemble | done: both methods read the embedding, `scanpy/aggregate` sums each membership, `metacells/evaluate` scores it in its space |
| 6 | Embeddings from nf-sc-embedding (submodule), scio 2.0, `metacells/assemble`, figures, this site; first tagged calendar release | done: released as 26-353, on nf-sc-embedding 0.1.1 |
| 7 | Registry publishing of the six modules | done: all six at 0.1.0 (2026-12-19); versions at 0.x from here on |
| 8 | New methods: k-means, MetaQ, SuperCell, MC2, mcRigor, EpiCarousel, LSMetacell ([planned pages](../methods/construction/index.md)) | – |
| – | Nextflow 27: nf-sc-embedding as a registry pipeline module instead of a submodule; the farm test setup, shared with nf-sc-embedding | – |
