---
title: Changelog
nav_order: 13
---

# Changelog

Every user-visible change, by release, is in
[`CHANGELOG.md`](https://github.com/cellgeni/nf-metacells/blob/main/CHANGELOG.md) in the repository.

- **Releases** use semantic versions, at 0.x for now: a release that breaks something (an input, an output, or a
  pipeline that includes `main.nf`) bumps the minor version, anything else the patch. `0.1.0` is the last release
  of the legacy pipeline, and `26-353`, the first built on nf-sc-embedding, the only calendar version. Run a
  release with `-r <version>`; `-r main` is the latest one. `software_versions.yml` records the versions that made
  a set of results.
- **Modules** have their own semantic versions, at 0.x too, in each module's `meta.yml`, and are published to the
  `cellgeni` namespace of the Nextflow registry. A published version never changes.
- **Changes not yet released** are on the `dev` branch, under "Unreleased" at the top of `CHANGELOG.md`.
