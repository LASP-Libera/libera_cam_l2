# Dockerfile for libera_cam_l2
#
# Adapted from the Dockerfile Hong Chen wrote for the internal cam_l2
# processing code (itself adapted from the Libera SDC team's own
# Dockerfile) -- same build shape, same uv-based install. See
# docs/DOCKER.md for exactly what differs here and why, and for what
# this entrypoint does and doesn't do yet.

FROM python:3.12-slim

# Install system dependencies
# =============================================================
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
    curl \
    git \
    gcc \
    build-essential \
    gfortran \
    cmake \
    openmpi-bin \
    libopenmpi-dev \
    ca-certificates && \
    update-ca-certificates && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*
# =============================================================
# No HDF4 system library here on purpose. docs/GETTING_STARTED.md
# section 3a documents a real local-machine (macOS) HDF4 build pain
# point for pyhdf (a libcam/cam_l2 dependency) -- but pyhdf's published
# Linux wheel (manylinux_2_27_x86_64, confirmed present for the
# pyhdf==0.11.7 this repo's uv.lock resolves to) vendors its own
# HDF4/JPEG/libtirpc/libkrb5 copies under pyhdf.libs/, so `uv sync`
# on this base image needs no libhdf4-dev / INCLUDE_DIRS / LIBRARY_DIRS
# at all. Verified directly (installed the wheel, ldd'd the extension,
# confirmed it links its own bundled libs, not a system one) -- not
# assumed from the macOS case. Same story for cartopy/shapely/pyproj
# (GEOS/PROJ are vendored in their Linux wheels too).


# Copy source
# =============================================================
# Submodules (software/er3t, software/shdom) must already be checked
# out on the HOST before `docker build` runs -- `git submodule update
# --init --recursive` (docs/GETTING_STARTED.md step 1). COPY only sees
# what's already on disk in the build context; it does not fetch them.
WORKDIR /app
COPY . .
# =============================================================


# Radiative transfer: SHDOM (git submodule, software/shdom)
# =============================================================
WORKDIR /app/software/shdom

# Set MPI compilers for CMake (shdom here is always MPI-linked, no
# separate serial build -- see docs/GETTING_STARTED.md section 2)
ENV CC=mpicc
ENV CXX=mpicxx
ENV FC=mpifort

RUN mkdir -p build && make mpi

ENV PATH="/app/software/shdom/build/bin:${PATH}"

# OpenMPI refuses to run as root ("prterun has detected an attempt to
# run as root") -- Docker containers run as root by default.
ENV OMPI_ALLOW_RUN_AS_ROOT=1
ENV OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

# er3t.common reads SHDOM_EXE at import time
ENV SHDOM_EXE="/app/software/shdom/build/bin/shdom"
# =============================================================


# Python packages
#   * er3t   (git submodule, software/er3t)
#   * libcam (forked-in, libcam/)
#   * cam_l2 itself (this repo's own l2/ package)
# =============================================================
WORKDIR /app

RUN pip install --no-cache-dir uv

RUN uv sync --no-install-project
RUN uv pip install -e software/er3t
RUN uv pip install -e libcam
RUN uv pip install -e .

ENV PATH="/app/.venv/bin:$PATH"
# =============================================================


# cam_l2 reference data (surface mask, land/ocean mask, BRDF
# climatology -- completely static, same for every run) is BAKED INTO
# this image via the COPY above, not mounted at runtime: Sebastian's
# call, 2026-11-03, since unlike L1B/ERA5 this data never varies
# per-orbit and a self-contained image is simpler to hand to SDC/AWS
# than one that needs a volume wired up at every run.
#
# IMPORTANT for whoever builds this image: data/sample/{surface_mask,
# cam_l1b,brdf_parms} must be REAL COPIES at build time, not the
# symlinks docs/GETTING_STARTED.md section 5b has you set up for local
# dev -- `docker build`'s context tar preserves symlinks as symlinks,
# and one pointing outside the build context (which these all do) is a
# dangling link once it's inside the image. `cp -rL` (not `ln -s`) the
# three directories into place before running `docker build` here. See
# docs/DOCKER.md.


# Container entry point
# =============================================================
# Runs the single-tile dev pipeline against an EXISTING input manifest
# -- no network / EARTHDATA_TOKEN needed for this path. This is NOT
# yet the official product-plus-output-manifest entrypoint an AWS
# deployment (ecr-upload / step-function-trigger) would need -- see
# docs/DOCKER.md for exactly what's missing before that's true.
#
# PYTHONUNBUFFERED (added 2026-12-09): without it, Python fully
# block-buffers stdout whenever it isn't attached to a TTY -- which a
# plain `docker run` (no -t) never is. Every `print()` in
# run_dev_step1.py's own pipeline (chop/pool_stripe_pixels/SHDOM/
# output-writing, several minutes of real work) would sit invisible in
# the buffer until the process exits, making a slow-but-healthy run
# LOOK hung with zero output. Same root cause as the stdout-buffering
# note in docs/ROADMAP.md item 1(a) for the nohup'd local orbit runs
# (fixed there with `python3 -u`); this is the Docker-path equivalent,
# set globally so it also covers a future non-interactive AWS launch,
# which won't have a TTY either.
ENV PYTHONUNBUFFERED=1
ENTRYPOINT ["python", "l2/run_dev_step1.py"]
CMD ["--help"]
# =============================================================
