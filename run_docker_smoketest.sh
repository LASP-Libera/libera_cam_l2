#!/bin/bash
# Build the libera_cam_l2 image and run it against an EXISTING input
# manifest, to smoke-test the container build itself. See
# docs/DOCKER.md. This is NOT the AWS deploy path (no equivalent of
# l2_cam's run_aws.sh exists yet -- see docs/DOCKER.md for why).
#
# Before running this: data/sample/surface_mask must be a REAL COPY in
# this repo checkout, not the symlink docs/GETTING_STARTED.md section
# 5b has you use for local dev -- `cp -rL` it into place first. It's
# the only cam_l2 reference data baked into the image (as of
# 2026-12-09; brdf_parms/cam_l1b are excluded from the build context
# entirely now -- see .dockerignore and docs/DOCKER.md).
#
# Usage:
#   ./run_docker_smoketest.sh /path/to/LIBERA_INPUT_MANIFEST_....json
set -euo pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <input-manifest.json>" >&2
    exit 1
fi

IMAGE_NAME="libera_cam_l2"
MANIFEST="$(realpath "$1")"
OUT_DIR="$(pwd)/output_l2"
mkdir -p "$OUT_DIR"

if [ -L data/sample/surface_mask ]; then
    echo "error: data/sample/surface_mask is a symlink -- docker build won't resolve it (see docs/DOCKER.md)." >&2
    echo "       cp -rL the real directory into place instead, then rerun." >&2
    exit 1
fi

docker build -t "$IMAGE_NAME" . --platform=linux/amd64

docker run --rm \
    -v "$(dirname "$MANIFEST")":/app/manifest_in:ro \
    -v "$OUT_DIR":/app/output_l2 \
    "$IMAGE_NAME" \
    --input-manifest "/app/manifest_in/$(basename "$MANIFEST")" \
    --write-l2-output --l2-output-dir /app/output_l2

echo "Output written to: $OUT_DIR"
