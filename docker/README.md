# Container images

Modules pin every image by an immutable tag; none uses `latest`. The CPU images are Seqera Containers (Wave)
builds of the conda environment files here, with their Python packages installed from pip; the CUDA and SEACells
images are our own builds on quay.io/cellgeni.

| Image | Contents | Used by |
|---|---|---|
| `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` ([scanpy](scanpy/environment.yml)) | Python 3.12, scanpy 1.12.6, anndata 0.13.4, pandas 2.3.3, scikit-misc, scikit-network | CPU path of hmetacells and scanpy/aggregate; metacells/evaluate, plot and assemble |
| `community.wave.seqera.io/library/python_python-igraph_scanpy_anndata_pruned:f3ed81f62305813f` ([igraph](igraph/environment.yml)) | Python 3.12, python-igraph 1.0.0, scanpy 1.12.5, anndata 0.13.4, pandas 2.3.3, scikit-learn 1.9.1, all from conda-forge at the scanpy image's versions (scanpy one patch behind) | supercell, epicarousel |
| `quay.io/cellgeni/rapids-singlecell:0.18.1` | the scanpy stack plus rapids-singlecell 0.18.1, RAPIDS 26.6 (cuDF, cuML, cuGraph, cuVS) and CuPy 14.2, CUDA 12 | GPU path of hmetacells and scanpy/aggregate |
| `quay.io/cellgeni/seacells:a1173c8-cpu`, `a1173c8-gpu` | SEACells at commit a1173c8, palantir 1.4.6, scanpy 1.12.6; `-gpu` adds cuML 26.6 and CuPy 14.2 | seacells |
| `community.wave.seqera.io/library/python_pytorch_einops_scanpy_pruned:6e339df6fb0b923f` ([metaq-cpu](metaq-cpu/environment.yml)) | Python 3.12, PyTorch 2.6.0 (CPU, the GPU image's version), einops 0.8.1, scanpy 1.12.5, anndata 0.13.4, pandas 2.3.3, all from conda-forge (scanpy one patch behind) | CPU path of metaq |
| `quay.io/cellgeni/metaq:9289d5d-gpu` | PyTorch 2.6.0 built for CUDA 12.4, scanpy 1.12.6, anndata 0.13.4, pandas 2.3.3, einops; MetaQ's code is vendored in the module | GPU path of metaq |
| `community.wave.seqera.io/library/python_pip_metacells_anndata_pruned:e4bbb052d68d78a2` ([metacells](metacells/environment.yml)) | Python 3.12, metacells 0.9.5, scanpy 1.12.6, anndata 0.13.4, pandas 2.3.3 | mc2 |

## Rules

- Every image runs Python 3.12 with anndata 0.13.4, scanpy 1.12.6 and pandas < 3, so CPU and GPU results compare.
  The conda-forge-only images have scanpy 1.12.5, since conda-forge has no 1.12.6 for Python 3.12; 1.12.6's fixes
  do not touch the `seurat` highly variable genes MetaQ selects.
- Wave images set no environment beyond `PATH`, so module scripts export `PYTHONNOUSERSITE=1` (packages in
  `~/.local` must not shadow the image's) and put the numba and matplotlib caches under `$TMPDIR` (images are
  read-only under Singularity).
- GPU images use CUDA 12 builds. The farm's driver (550) supports CUDA 12.4 and runs the CUDA 12.9 wheels through
  minor-version compatibility; CUDA 13 needs driver 580 or newer. The CUDA libraries come from the wheels and the
  driver from the host (Singularity `--nv`, Docker `--gpus all`), so every GPU image starts from `python:3.12-slim`.
- On the farm, Nextflow pulls images into `/nfs/cellgeni/singularity/images`. To pull one by hand, keep
  `SINGULARITY_TMPDIR` on local disk: a temporary directory on lustre gave an unpadded squashfs that the kernel
  refused to mount ("bad superblock").
- metacells (MC2) installs pre-built wheels compiled for AVX2 and FMA; on a CPU without them its import stops with
  an error of its own. The farm's `normal` queue has both on every host: its 115 hosts (`standard_hosts`) are 73
  of LSF model `Intel_Platinum` (Xeon Gold 6226R and 6242, Cascade Lake) and 42 AMD EPYC 7713, and
  `grep -w avx2 /proc/cpuinfo` found AVX2 and FMA on one node of each (2026-12-19).

## Wave images (CPU)

`<image>/environment.yml` pins conda-forge Python 3.12 and the Python packages: from pip under `pip:` (scanpy,
metacells), or from conda-forge only (igraph, metaq-cpu). Wave freezes each build into the public
`community.wave.seqera.io` registry, tagged with a hash of the build: any change to the file, comments included,
gives a new tag. Build after editing a file and copy the printed name into the modules, their READMEs, this table
and `.github/workflows/ci.yml`:

```bash
module load cellgen/nextflow/26.10.7
cd docker/wave && nextflow inspect <image>.nf -concretize   # 5-10 min per new build; unchanged files return at once
```

- **pip needs a token.** Since December 2026 Wave builds environments with pip packages only for authenticated
  users: export a Seqera Platform access token as `TOWER_ACCESS_TOKEN` first. conda-forge-only environments build
  without one, so new images use conda-forge packages where they exist.
- **One script per image,** because `nextflow inspect` resolves every process of a script: a script that also named
  the scanpy image would fail without a token even when only the igraph one is wanted.

## quay.io images (CUDA, SEACells)

- `requirements*.in` lists what an image needs; `requirements*.txt` is the lock the build installs. The SEACells
  locks are the environments of the Phase 0 spike. After editing an `.in` file, recompile its lock:

  ```bash
  uv pip compile docker/<image>/requirements.in -o docker/<image>/requirements.txt \
      --python-version 3.12 --python-platform x86_64-manylinux_2_28 --no-header
  ```

- docker/metaq's lock also takes `--index-strategy unsafe-best-match --emit-index-url`: torch comes from the
  PyTorch CUDA 12.4 index, everything else from PyPI, and the build installs with the same strategy.
- Tags name the tool version (for SEACells, its commit and variant; for metaq, the MetaQ commit its module vendors).
  Once a module uses a tag it is never overwritten: a rebuild with the same tool version is pushed as `<tag>-2`,
  `<tag>-3`, …
- Images are read-only under Singularity, so their Dockerfiles send the numba, CuPy and matplotlib caches to `/tmp`.

The cellgeni Docker daemon builds and pushes images but does not run containers:

```bash
module load cellgen/docker
docker build --build-arg VARIANT=gpu -t quay.io/cellgeni/seacells:a1173c8-gpu docker/seacells
docker push quay.io/cellgeni/<image>:<tag>
```

The quay robot can push to a repository but not create one: an organisation admin creates it, gives the robot
write access and makes it public, so that the farm and CI can pull without logging in.

## Test the images

- CPU: CI runs `pytest shared/python tests/python` inside the scanpy image, `tests/python/test_seacells_fit.py`
  inside the SEACells CPU image, `tests/python/test_metaq.py` inside the metaq CPU image and
  `tests/python/test_mc2.py` inside the metacells image. The module nf-tests run on the farm, by hand
  (`--profile singularity`).
- GPU: `tests/gpu/run_smoke.sh` submits one LSF job per GPU model (A100 and H100 by default) that runs
  `tests/gpu/smoke_rapids.py`, `tests/gpu/smoke_seacells.py` and `tests/gpu/smoke_metaq.py` in the GPU images, and
  the CPU/GPU parity checks. Run it after changing a GPU image.
