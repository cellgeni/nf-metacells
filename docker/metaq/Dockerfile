# quay.io/cellgeni/metaq:9289d5d-gpu: PyTorch 2.6.0 (CUDA 12.4 wheels) and scanpy 1.12.6 for the metaq module of
# nf-metacells (see docker/README.md). MetaQ's code at commit 9289d5d is vendored in the module, not installed here.
# The CUDA libraries come from the wheels; the driver comes from the host.
ARG PYTHON_IMAGE=python:3.12.16-slim-bookworm

FROM ${PYTHON_IMAGE} AS build
RUN pip install --no-cache-dir uv==0.13.5
COPY requirements.txt /tmp/requirements.txt
# The lock pins torch to the PyTorch index and everything else to PyPI: take each pin from whichever index has it
RUN uv venv /env --python /usr/local/bin/python3.12 \
    && uv pip install --python /env/bin/python --no-cache --compile-bytecode --index-strategy unsafe-best-match \
        -r /tmp/requirements.txt

FROM ${PYTHON_IMAGE}
LABEL org.opencontainers.image.source="https://github.com/cellgeni/nf-metacells" \
      org.opencontainers.image.description="PyTorch 2.6.0 cu124, scanpy 1.12.6 for MetaQ 9289d5d (GPU) in nf-metacells"
# procps: Nextflow reads task metrics with ps
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /env /env
# Images are read-only under Singularity: numba, Triton and matplotlib caches go to /tmp
ENV PATH="/env/bin:$PATH" \
    PYTHONNOUSERSITE=1 \
    NUMBA_CACHE_DIR=/tmp/numba \
    TRITON_CACHE_DIR=/tmp/triton \
    MPLCONFIGDIR=/tmp/matplotlib \
    NVIDIA_VISIBLE_DEVICES=all \
    NVIDIA_DRIVER_CAPABILITIES=compute,utility
COPY Dockerfile requirements.in requirements.txt /docker/
