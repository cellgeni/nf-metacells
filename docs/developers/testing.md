---
title: Testing
parent: Developers
nav_order: 3
---

# Testing
{: .no_toc }

What to run before a commit, and where. GitHub CI runs lint, the shared-file check, module validation and the
Python tests; module nf-tests, the test profiles and the GPU checks run on the Sanger farm, by hand. The login node is
CPU-throttled, so run anything heavier than a unit test on a compute node
(`bsub -Is -q cpu-interactive -n 4 -M 32000 -R "select[mem>32000] rusage[mem=32000]" <command>`).

1. TOC
{:toc}

## Setup

```bash
module load cellgen/nextflow/26.10.7 cellgen/nf-test cellgen/uv
git submodule update --init
```

## Lint

```bash
nextflow lint . -exclude pipelines -exclude .git -exclude .lineage -exclude .nextflow -exclude .nf-test \
    -exclude nf-test.config -exclude work
```

It must report 0 errors. The submodule has its own lint and CI, and an `-exclude` replaces the defaults, hence the
list. `scripts/sync_shared.sh --check` checks that every module's copy of `scio.py` matches `shared/python/scio.py`.

## Module tests

```bash
nf-test test modules/cellgeni/<tool>[/<step>] --profile singularity
```

The tests read embeddings from the slim objects in `tests/data` (`*.embeddings.h5ad`) and chain modules with
`setup { run('PROCESS') { … } }`. `nextflow module validate modules/cellgeni/<tool>[/<step>]` checks a module's
`meta.yml`.

## Python tests

They run inside the CPU images, as in CI: `pytest shared/python tests/python` in the scanpy image, and
`tests/python/test_seacells_fit.py` in the SEACells CPU image. pytest is not in the images: `pip install --target` it
into `.dev/` and add that folder to `PYTHONPATH`.

## Test profiles

```bash
nextflow run . -profile test,singularity,local          # also test_atac, test_multiome, test_10x, test_embeddings
nextflow run . -profile test,singularity,local -stub-run  # a quick wiring check
```

Run them from the repository root (the test samplesheets use paths relative to it), on a compute node. The test
data are synthetic; `tests/data/make_test_data.py` makes them.

## GPU checks

`tests/gpu/run_smoke.sh` submits one LSF job per GPU model: a smoke test of the RAPIDS image and the CPU-against-GPU
parity checks (`tests/gpu/parity_*.py`). Building and tagging the images is in `docker/README.md`.

## The docs site

The site is `docs/`, built by GitHub Pages from `dev` (on every push) with the [Just the Docs](https://just-the-docs.com) theme.

- **PBMC10K figures and numbers.** `docs/_scripts/pbmc10k/run.sh` runs the pipeline on PBMC10K and copies its
  figures into `docs/assets/pbmc10k/` and its numbers into `docs/_data/pbmc10k.json`, which the method pages read:
  ```bash
  bsub -q normal -n 2 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o pbmc10k.%J.out \
      bash docs/_scripts/pbmc10k/run.sh
  ```
  Rerun it when a method, its defaults or the figures change, and commit the new assets with the change.
- **Build and check.** A local build uses the `github-pages` gem (`docs/Gemfile`); on the farm the maintainers build
  in a Ruby image and check every page, link, anchor, formula and include before a release.
- **Page layout.** Each method page has the same sections: At a glance, How it works, In the pipeline, On PBMC10K
  and References. A planned method has a `{: .planned }` callout and only At a glance, How it works and References.
  Titles are unique (parents are matched by title), and links between pages are written as `page.md`.
