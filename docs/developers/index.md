---
title: Developers
nav_order: 12
has_children: true
---

# Developers

For changing the pipeline or its modules. The maintainer notes in
[`CLAUDE.md`](https://github.com/cellgeni/nf-metacells/blob/main/CLAUDE.md) hold the conventions and known gotchas in
full; these pages explain the design and the tests.

| Page | Read it when |
|---|---|
| [Architecture](architecture.md) | You want to know why the pipeline is built as it is: layers, nf-sc-embedding as included, modules, records, CPU and GPU, outputs |
| [Adding a method](adding-a-method.md) | You are adding a metacell method |
| [Testing](testing.md) | You are about to commit: lint, module tests, Python tests, test profiles, GPU checks, the docs site |
| [Roadmap](roadmap.md) | You want to know what exists and what comes next |

## Repository layout

```
main.nf                    params {}, the sheets, the SC_EMBEDDING call, the entry workflow, output {}
workflows/metacells.nf     spaces, methods, evaluation, figures, aggregation, assembly
workflows/types.nf         the pipeline's record types
modules/cellgeni/<tool>/[<step>/]   main.nf, meta.yml, README.md, resources/usr/bin/ (scripts), tests/
shared/python/scio.py      the I/O helper every step script uses (copied into each module by scripts/sync_shared.sh)
conf/modules.config        our processes' arguments, resources and accelerators
conf/test*.config          the test profiles
pipelines/nf-sc-embedding  the embeddings pipeline, a git submodule pinned to a release tag
assets/                    the default runs sheets
docker/                    the images' environments and Dockerfiles
tests/                     test data, Python tests, GPU smoke and parity checks
docs/                      this site; docs/_scripts/pbmc10k/ makes its PBMC10K figures and numbers
```
