---
title: Modules
parent: Reference
nav_order: 4
---

# Modules
{: .no_toc }

Each step of the pipeline is a module in `modules/cellgeni/`, with its own version, containers, README and nf-tests.
They take a record and emit a record, so they can be used outside the pipeline, and are published to the Nextflow
registry under the `cellgeni` namespace. Modules use semantic versions at 0.x: a breaking change bumps the minor
version (0.1.2 to 0.2.0), anything else the patch. A published version never changes.

1. TOC
{:toc}

## The modules

| Module | Version | Process | Step | CPU container | GPU container |
|---|---|---|---|---|---|
| [`seacells`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/seacells/README.md) | 0.1.0 | `SEACELLS` | [SEACells](../methods/construction/seacells.md) | `quay.io/cellgeni/seacells:a1173c8-cpu` | `quay.io/cellgeni/seacells:a1173c8-gpu` |
| [`hmetacells`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/hmetacells/README.md) | 0.1.0 | `HMETACELLS` | [Hierarchical metacells](../methods/construction/hmetacells.md) | scanpy (Wave) | `quay.io/cellgeni/rapids-singlecell:0.18.1` |
| [`metacells/evaluate`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/evaluate/README.md) | 0.1.0 | `METACELLS_EVALUATE` | [Evaluation](../methods/evaluation/index.md) | scanpy (Wave) | |
| [`metacells/plot`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/plot/README.md) | 0.1.0 | `METACELLS_PLOT` | [Visualisation](../methods/visualisation/index.md) | scanpy (Wave) | |
| [`scanpy/aggregate`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/scanpy/aggregate/README.md) | 0.1.0 | `SCANPY_AGGREGATE` | [Aggregation](../methods/aggregation/index.md) | scanpy (Wave) | `quay.io/cellgeni/rapids-singlecell:0.18.1` |
| [`metacells/assemble`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/assemble/README.md) | 0.1.0 | `METACELLS_ASSEMBLE` | each dataset's metacells object | scanpy (Wave) | |

"scanpy (Wave)" is `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90`, built by
Seqera Containers from `docker/scanpy/environment.yml`. The embedding steps are nf-sc-embedding's modules: see its
[modules](https://cellgeni.github.io/nf-sc-embedding/reference/routes/#processes).

## Using a module

```nextflow
nextflow.enable.types = true
include { SEACELLS } from 'cellgeni/seacells'

SEACELLS(channel.of(record(id: 'S1.gex.pca', adata: file('S1.gex.embeddings.h5ad'), embedding: null,
                           embedding_key: 'obsm/X_pca', output_prefix: null, meta: null)))
```

Each README lists the module's input and output records, its `ext.args`, and the behaviour worth knowing. Every module
reports its tools' versions on the `versions` topic; the pipeline writes them to
`pipeline_info/software_versions.yml`.
