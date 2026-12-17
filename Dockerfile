# Dockerfile for libera_cam_l2
#
# Adapted from the Dockerfile Hong Chen wrote for the internal cam_l2
# processing code (itself adapted from the Libera SDC team's own
# Dockerfile) -- same build shape, same uv-based install. See
# docs/DOCKER.md for exactly what differs here and why, and for what
# this entrypoint does and doesn't do yet.

FROM python:3.12-slim

# Set automatically by BuildKit/buildx for the image being built (not the
# host) -- "amd64" or "arm64". Used below to work around pyhdf having no
# published linux/arm64 wheel (see the uv sync step).
ARG TARGETARCH

# Added 2026-12-16, per Sebastian/Gavin's AWS finding: output NetCDF
# products need a real `version=` that actually means something, not
# write_cf_cam_output.py's own hardcoded "0.1.0" default. Pass
# --build-arg ALGORITHM_VERSION=X.Y.Z with the SAME string you're about
# to `docker build -t ...:X.Y.Z` / `libera-utils ecr-upload` this image
# with, so the image tag and the version baked into every output
# product's filename/attrs are always the same number, typed once. Falls
# back to 0.1.0 if omitted (e.g. a local dev build with no version in
# mind yet).
ARG ALGORITHM_VERSION=0.1.10rc1
ENV ALGORITHM_VERSION=${ALGORITHM_VERSION}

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

# pyhdf (a hard er3t dependency, pulled in because er3t/__init__.py
# eagerly imports er3t.util/.dev/.cli/.pre -- which import pyhdf.SD at
# module level for legacy MODIS/VIIRS-HDF4 readers and CLI tools --
# publishes NO linux/arm64 wheel (checked: only manylinux_x86_64,
# win_amd64, and macosx_arm64 wheels exist for 0.11.7). Building it from
# source needs real HDF4 headers this image deliberately omits (see the
# note above the apt-get block). But nothing in this repo's own run path
# (run_dev_step1.py / run_orbit.py / cld.py's RT+BRDF code) ever calls
# into those HDF4 readers -- `import er3t` just needs pyhdf to be
# IMPORTABLE, not functional (verified 2026-12-09: grepped l2/ and src/
# for er3t.util.modis/.viirs/.daac/.vis/.cli/.pre.aer references -- none
# outside fetch_proxy_scene.py and a standalone test script, neither of
# which this container runs). So on arm64 we skip installing the real
# pyhdf and drop in a no-op stub instead; amd64 is untouched and keeps
# getting the real wheel. If a future code path genuinely needs to read
# HDF4 data on arm64, this stub will raise NotImplementedError loudly at
# the point of use -- see pyhdf_stub/ for exactly what it fakes.
RUN if [ "$TARGETARCH" = "arm64" ]; then \
        uv sync --no-install-project --no-install-package pyhdf; \
    else \
        uv sync --no-install-project; \
    fi
COPY pyhdf_stub /tmp/pyhdf_stub
RUN if [ "$TARGETARCH" = "arm64" ]; then \
        uv pip install /tmp/pyhdf_stub; \
    fi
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


# AWS one-day test ancillary data (ERA5, VIIRS BRDF) -- date-specific,
# TEMPORARY, added 2026-12-09 per Matt Watwood/SDC's reply: for the
# first AWS Step-Function test (date 2026-07-12), ERA5 and BRDF aren't
# manifestable on SDC's side yet, so they asked for these to be baked
# into the image too, same as the static reference data above. Unlike
# that data, this needs refreshing/removing once a new date is tested
# or SDC starts manifesting these -- see data/aws_test_ancillary/
# README.md for exactly what goes here and how to populate it, and
# docs/DOCKER.md for the still-open question of what manifest path
# convention cam_l1b/rad_l1b should use for AWS-staged L1B (NOT baked
# in -- SDC auto-stages those by trigger date, manifest-driven as
# before). Already brought in by the `COPY . .` above (not excluded in
# .dockerignore) -- no separate COPY needed here; ends up in the image
# at /app/data/aws_test_ancillary/{era5.nc,brdf_land.h5}.


# Container entry point
# =============================================================
# Default ENTRYPOINT: a thin wrapper (l2/run_aws_entrypoint.py) around
# the real whole-orbit driver (run_orbit.py) -- NOT run_orbit.py or
# run_dev_step1.py directly; see that wrapper's own module docstring
# for exactly why, and for the (currently hardcoded, deliberately
# "skinny" first-test) --stride/--max-tiles/--camera-track-max-frames
# values it passes through. Takes the input manifest path as a single
# BARE POSITIONAL argument (CMD [""] below, overridden at launch by
# whatever supplies the real path -- a real Step-Function trigger, or
# a local `docker run ... "$IMAGE_NAME" /app/manifest_in/<file>.json`,
# see run_docker_aws_entrypoint_test.sh), matching Hong's L2a
# main_cam_l2.py convention. Changed 2026-12-11 (Sebastian: "that
# architecture has been altered since Hong originally wrote this ...
# that is the correct way") away from this image's previous default
# of run_dev_step1.py's own --input-manifest flag-based CLI, which was
# never actually the AWS entrypoint in the first place (see the
# now-stale comment this replaces, and docs/DOCKER.md). The
# single-tile dev harness (run_dev_step1.py) is still in the image --
# see run_docker_smoketest.sh, which now explicitly overrides
# --entrypoint to reach it directly, the same way run_docker_gappy.sh
# already overrides it to reach run_orbit.py directly for local
# (non-AWS-skinny) whole-orbit testing.
#
# PYTHONUNBUFFERED (added 2026-12-09): without it, Python fully
# block-buffers stdout whenever it isn't attached to a TTY -- which a
# plain `docker run` (no -t) never is. Every `print()` in this
# pipeline (chop/pool_stripe_pixels/SHDOM/output-writing, several
# minutes of real work per tile) would sit invisible in the buffer
# until the process exits, making a slow-but-healthy run LOOK hung
# with zero output. Same root cause as the stdout-buffering note in
# docs/ROADMAP.md item 1(a) for the nohup'd local orbit runs (fixed
# there with `python3 -u`); this is the Docker-path equivalent, set
# globally so it also covers a real non-interactive AWS launch, which
# won't have a TTY either.
ENV PYTHONUNBUFFERED=1
ENTRYPOINT ["python", "l2/run_aws_entrypoint.py"]
CMD [""]
# =============================================================
