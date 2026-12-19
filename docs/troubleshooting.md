---
title: Troubleshooting
nav_order: 11
---

# Troubleshooting
{: .no_toc }

Errors and surprises, by area, with the message as the pipeline prints it. A failed task's own log is in its work
directory (`.command.log`, `.command.err`), which Nextflow names in its error report. Errors of the embedding steps are
nf-sc-embedding's: see its [troubleshooting](https://cellgeni.github.io/nf-sc-embedding/troubleshooting/).

1. TOC
{:toc}

## Reading an error

- **When a task fails,** Nextflow prints its process name, its command, its exit status, the end of its error output
  and its work folder. That folder holds the script (`.command.sh`) and its full log (`.command.log`).
- **Memory and time:** tasks killed for memory are retried with more; SEACells asks for memory by the size of its
  fit (12 dense cells × metacells matrices, at least 8 GB) and time for `--seacells_max_iter` iterations three times
  over. To raise a request, pass a config with `-c`:

  ```groovy
  process {
      withName: 'SEACELLS' {
          memory = { 200.GB * task.attempt }
      }
  }
  ```
- **After fixing,** launch the same command with `-resume`: finished tasks are reused.

## Launching

**`hmetacells needs --hmetacells_n_min, --hmetacells_n_max and --constrain_by (the obs column to build metacells within)`**
: Hierarchical metacells have no defaults for these: give all three, e.g. `--constrain_by celltype
  --hmetacells_n_min 25 --hmetacells_n_max 100`.

**`--embeddings starts from existing embeddings, so it takes neither --input nor --runs`**
: Give either a samplesheet (with or without a runs sheet) or an embeddings sheet.

**`Parameter … is not declared`**
: The parameter was renamed or removed: [Migrating](reference/migrating.md) lists the new names.

**An include error naming `pipelines/nf-sc-embedding`**
: A clone without its submodule. Run `git submodule update --init`, or clone with `--recurse-submodules`.
  `nextflow run cellgeni/nf-metacells` fetches it itself.

**The results are in `results/`, not in the `outdir` of my config file**
: `outdir` set in a `-c` config file is read after the output paths are fixed. Give `--outdir` on the command line.

## SEACells

**`SEACells did not converge in 50 iterations`** (a warning; the task succeeds)
: The partition is usable, and the summary says `converged: false`. The fit is seeded, so a rerun gives the same
  result: raise `--seacells_max_iter` if the RSS was still falling (the task log has one line per iteration), or
  accept it when the last iterations changed it little.

**`NaN gradient entries in the … update`** (`FloatingPointError`)
: The kernel has NaN values. The usual cause, cells with 7 or more exact copies in the embedding, is fixed by the
  module's jitter (`jittered … cells by …: exact copies would give a zero kernel bandwidth` in the log); otherwise
  look for NaN or infinite values in the embedding itself.

**`--n-metacells … is outside 1..… (the number of cells)`**
: `--seacells_n_metacells` is larger than the dataset, or a dataset is smaller than `--metacell_size`. Lower them,
  or leave the small dataset out.

**A SEACells task runs for hours, or is killed for time**
: A fit's time grows as cells³ at a fixed metacell size. From about 100,000 cells use a GPU (`--seacells_engine gpu`,
  A100 or H100) or larger metacells ([Large datasets](guides/large-data.md)). On the farm, a killed task is retried in a
  longer queue.

**`n_waypoint_eigs … -> … for … metacells`** (a warning)
: Very few metacells: Palantir's waypoints need at most one more diffusion component than metacells, so the count was
  lowered. Harmless.

## Hierarchical metacells

**`… of … metacells hold fewer than … cells`** (a warning)
: Parts of some labels' graphs split off below `--hmetacells_n_min`. A few are expected at uneven branches of the tree.
  Very many mean the hierarchy fragments: check that `--hmetacells_method` is `paris`, the default; `louvain`
  fragments metacells ([Hierarchical metacells](methods/construction/hmetacells.md)).

**`… cells have no … and are unassigned`** (a warning)
: Those cells have no value in the `--constrain_by` column; they stay in the outputs, in no metacell.

**`--n-min … must be below --n-max …`**
: `--hmetacells_n_min` has to be smaller than `--hmetacells_n_max`.

## Evaluation and figures

**`obs/celltype is not in …: no purity`**, **`no obs/celltype in …: cells are drawn uncoloured`** (warnings)
: The dataset has no `--label_key` column. Add the labels through the samplesheet's `metadata` CSV, or point
  `--label_key` at the column you have.

## GPU

**The job is refused with "not an AI acceleration queue"**
: The cost code `s4690` is for `tiger22-inference` and `cub22-inference` only. Drop `--costcode` for `--gpu_queue gpu`.

**GPU jobs wait for hours**
: `tiger22-inference` forwards to a remote cluster that can stay busy. Use `--gpu_queue gpu`, or `--engine cpu` for
  small data ([GPU, engines and queues](guides/engines.md)).

**`the matrix has … non-zeros, more than cuSPARSE can index (…): run this step on CPU`**
: GPU sparse routines index with 32-bit integers. Run that step on the CPU (`--aggregate_engine cpu`, or the method's
  engine).

**`cuSPARSE failed (…); falling back to the CPU`** (a warning in a SEACells task)
: The GPU fit failed once and the CPU finished it; the summary records `gpu: false` and `gpu_fallback: true`.
