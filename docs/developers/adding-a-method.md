---
title: Adding a method
parent: Developers
nav_order: 2
---

# Adding a metacell method
{: .no_toc }

A metacell method only has to write a membership table: evaluation, figures, aggregation, assembly and publishing all
work from that table, so they need no change.

1. TOC
{:toc}

## Steps

1. **A module** `cellgeni/<method>` taking `record(id, adata, embedding?, embedding_key, meta?, output_prefix?)` and
   writing `<id>.membership.csv` (`barcode,metacell`; an empty metacell is an unassigned cell) plus a JSON summary.
   A method with a GPU path takes `meta: Record?`, carries `label 'process_gpu'` and switches container and code
   path on `task.accelerator`; it never sets the accelerator itself.
2. **The workflow:** in `workflows/metacells.nf`, a call on `basis` filtered on `methods`, with `meta.engine`
   resolved like the others, and its outputs mixed into `runs`, the shape `SEACELLS` and `HMETACELLS` follow.
3. **Parameters:** a `<method>_*` group in `nextflow_schema.json` and `params {}`, its engine override
   (`--<method>_engine`), and its `ext.args` in `conf/modules.config` under its exact process name. A GPU-capable
   process joins the `withName` that turns `meta.engine` into an accelerator.
4. **Tests:** the module's nf-test on `tests/data`, its Python tests, and a test profile run.
5. **Docs:** its page under [Methods → Metacell construction](../methods/construction/index.md), in the layout every
   method page shares, with its PBMC10K section from a rerun of `docs/_scripts/pbmc10k/run.sh`
   ([Testing](testing.md#the-docs-site)), a row in the construction table, and a `CHANGELOG.md` entry.

## Labels and sizes

Labels have two roles: `--constrain_by` builds metacells within groups, and `--label_key` gives the purity and the
figures' colours (a dataset without that column is skipped with a warning). `--metacell_size` sets a target
granularity shared by the methods that take one, so they can be compared fairly.
