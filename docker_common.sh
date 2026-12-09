# Shared helpers for this repo's run_docker_*.sh scripts. Source this,
# don't execute it directly. Added 2026-12-09 when run_docker_gappy.sh
# was split out of run_docker_smoketest.sh, so the platform-detection
# and manifest-mount logic (both independently debugged/fixed this
# session -- see docs/DOCKER.md's "Still open" log) live in one place
# instead of two copies that can silently drift apart.

# Sets DOCKER_PLATFORM (respects an existing env override) based on
# the host's own architecture -- see docs/DOCKER.md: forcing amd64 on
# an Apple Silicon Mac means every local run pays a ~9-10x Rosetta
# emulation tax on the numpy/xarray-heavy matching/BRDF-grid code, not
# just the SHDOM step. Override with DOCKER_PLATFORM=linux/amd64 (or
# linux/arm64) when a specific target architecture is actually needed,
# e.g. testing a real AWS-bound x86_64 build.
detect_docker_platform() {
    if [ -z "${DOCKER_PLATFORM:-}" ]; then
        case "$(uname -m)" in
            arm64|aarch64) DOCKER_PLATFORM="linux/arm64" ;;
            x86_64|amd64)  DOCKER_PLATFORM="linux/amd64" ;;
            *)
                echo "warning: unrecognized host arch '$(uname -m)' -- defaulting to linux/amd64. Set DOCKER_PLATFORM to override." >&2
                DOCKER_PLATFORM="linux/amd64"
                ;;
        esac
    fi
    echo "Building for platform: $DOCKER_PLATFORM (host arch: $(uname -m); override with DOCKER_PLATFORM=...)"
}

# Prints (one per line) every host directory a manifest's own LOCAL
# (non-s3://) file paths live in -- see docs/DOCKER.md: a manifest can
# list files outside this repo entirely (a sibling repo's DITL2 tree)
# or inside it but excluded from the build context (l2/data/, via
# .dockerignore, since it's local/generated output not a build input).
# Both need a live bind mount, not a COPY. Caller loops the output into
# `-v "$dir:$dir:ro"` args -- same absolute path on both sides, so the
# manifest JSON's paths resolve unmodified inside the container.
manifest_mount_dirs() {
    python3 - "$1" <<'PYEOF'
import json, os, sys
with open(sys.argv[1]) as f:
    manifest = json.load(f)
dirs = set()
for entry in manifest.get("files", []):
    fname = entry.get("filename", "")
    if fname.startswith("s3://") or fname.startswith("s3a://"):
        continue
    if os.path.isabs(fname):
        dirs.add(os.path.dirname(fname))
for d in sorted(dirs):
    print(d)
PYEOF
}
