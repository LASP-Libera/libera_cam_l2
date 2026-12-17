#!/bin/bash
# Local test of this image's DEFAULT entrypoint (l2/run_aws_entrypoint.py
# -> run_orbit.py's hardcoded "skinny" AWS-test pass), exercising the
# EXACT invocation convention a real Step-Function trigger is expected
# to use: no --entrypoint override, just the bare input-manifest path
# as the container's command (see Dockerfile's "Container entry
# point" comment and l2/run_aws_entrypoint.py's own module
# docstring). Run this BEFORE spending a real
# `libera-utils ecr-upload`/`step-function-trigger` cycle on this
# image (2026-12-11, Sebastian: "write a dedicated entrypoint wrapper
# that accesses this code just like our previous gappy smoke test
# did").
#
# Builds for the HOST's own architecture by default (see
# docker_common.sh's detect_docker_platform -- same reasoning as
# run_docker_smoketest.sh: this is for validating the WRAPPER'S OWN
# logic quickly, not timing the real amd64 target). The real
# ecr-upload build must still force linux/amd64, same as Hong's
# run_aws.sh -- that happens separately, at push time, not here.
#
# Usage:
#   ./run_docker_aws_entrypoint_test.sh /path/to/LIBERA_INPUT_MANIFEST_....json
set -euo pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <input-manifest.json>" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/docker_common.sh"

detect_docker_platform

IMAGE_NAME="libera_cam_l2"
MANIFEST="$(realpath "$1")"
OUT_DIR="$(pwd)/output_l2"
mkdir -p "$OUT_DIR"

if [ -L data/sample/surface_mask ]; then
    echo "error: data/sample/surface_mask is a symlink -- docker build won't resolve it (see docs/DOCKER.md)." >&2
    echo "       cp -rL the real directory into place instead, then rerun." >&2
    exit 1
fi

docker build -t "$IMAGE_NAME" . --platform="$DOCKER_PLATFORM"

# Same manifest-driven bind-mounting as run_docker_smoketest.sh/
# run_docker_gappy.sh -- see docker_common.sh's manifest_mount_dirs().
MOUNT_ARGS=()
while IFS= read -r dir; do
    [ -n "$dir" ] && MOUNT_ARGS+=(-v "$dir:$dir:ro")
done < <(manifest_mount_dirs "$MANIFEST")

BRDF_PARMS_DIR="$SCRIPT_DIR/data/sample/brdf_parms"
if [ -d "$BRDF_PARMS_DIR" ]; then
    MOUNT_ARGS+=(-v "$BRDF_PARMS_DIR:/app/data/sample/brdf_parms:ro")
fi

# See run_docker_gappy.sh for why MOUNT_ARGS[@] is gated behind a
# length check (bash 3.2 / macOS's /bin/bash empty-array bug under
# `set -u`).
DOCKER_RUN_ARGS=(
    run --rm
    -v "$(dirname "$MANIFEST")":/app/manifest_in:ro
    -v "$OUT_DIR":/app/output_l2
)
if [ ${#MOUNT_ARGS[@]} -gt 0 ]; then
    DOCKER_RUN_ARGS+=("${MOUNT_ARGS[@]}")
fi
DOCKER_RUN_ARGS+=(
    --platform="$DOCKER_PLATFORM"
    "$IMAGE_NAME"
    "/app/manifest_in/$(basename "$MANIFEST")"
)

docker "${DOCKER_RUN_ARGS[@]}"

echo "Output written to: $OUT_DIR/orbit_run_aws_test"
