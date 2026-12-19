# quay.io/cellgeni/metacells:0.9.5: tanaylab's metacells (MC2) for nf-metacells' cellgeni/mc2 module (see
# docker/README.md). metacells is on PyPI only, and Wave builds pip packages only for signed-in users.
ARG PYTHON_IMAGE=python:3.12.16-slim-bookworm

FROM ${PYTHON_IMAGE} AS build
RUN pip install --no-cache-dir uv==0.13.5
COPY requirements.txt /tmp/requirements.txt
RUN uv venv /env --python /usr/local/bin/python3.12 \
    && uv pip install --python /env/bin/python --no-cache --compile-bytecode -r /tmp/requirements.txt

FROM ${PYTHON_IMAGE}
LABEL org.opencontainers.image.source="https://github.com/cellgeni/nf-metacells" \
      org.opencontainers.image.description="metacells 0.9.5 (MC2) for nf-metacells"
# procps: Nextflow reads task metrics with ps
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /env /env
# Images are read-only under Singularity: numba and matplotlib caches go to /tmp
ENV PATH="/env/bin:$PATH" \
    PYTHONNOUSERSITE=1 \
    NUMBA_CACHE_DIR=/tmp/numba \
    MPLCONFIGDIR=/tmp/matplotlib
COPY Dockerfile requirements.in requirements.txt /docker/
