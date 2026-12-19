---
title: Changelog
nav_order: 13
---

# Changelog

Every user-visible change, by release, is in
[`CHANGELOG.md`](https://github.com/cellgeni/nf-metacells/blob/main/CHANGELOG.md) in the repository.

- **Releases** use calendar versions, `YY-DDD` (year and day of the year), from the first release built on
  nf-sc-embedding; `0.1.0` is the last release of the legacy pipeline. Run a release with `-r <version>`; `-r main`
  is the latest one. `software_versions.yml` records the versions that made a set of results.
- **Modules** have their own semantic versions, in each module's `meta.yml`, for the `cellgeni` namespace of the
  Nextflow registry; the current versions are published in phase 7 of the [roadmap](developers/roadmap.md). A
  published version never changes.
- **Changes not yet released** are on the `dev` branch, under "Unreleased" at the top of `CHANGELOG.md`.
