#!/usr/bin/env python3
"""AWS Step-Function container entrypoint (Sebastian, 2026-12-11).

Default ENTRYPOINT for this image, replacing run_dev_step1.py there
(see Dockerfile) -- this is what a real Step-Function-triggered run
on AWS actually launches.

Adapts Hong's L2a proven AWS invocation convention (main_cam_l2.py:
the input manifest path supplied as a single BARE POSITIONAL
argument, via the Step Function overriding this image's Docker CMD
at launch time -- see ~/Libera/L2a/l2_cam/run_aws.sh and
main_cam_l2.py's own argparse) to run_orbit.py's CLI, which -- like
every other script in this repo -- takes --input-manifest as a named
flag everywhere else (local/gappy/smoketest scripts, docs) and is
NOT being changed here, since that would break every existing caller.
This wrapper is the only thing that needs to know about the
positional convention.

For this first AWS-wiring test ONLY (per Sebastian, 2026-12-11,
tightened further 2026-12-12 for the very first LOCAL dry run of this
new entrypoint: "let's make it much smaller... target maybe 20
minutes. Then we'll take that to AWS, and only then we test it for
more data"): defaults to a deliberately tiny pass of run_orbit.py -- a
wide stride and a very small max-tiles ceiling, plus a capped
camera-track-max-frames -- sized to finish in well under 20 minutes
on a local Docker run, purely to prove the plumbing (wrapper arg
parsing, baked-ancillary resolution, manifest-mounted L1B, exactly-
one output manifest) works end to end before spending any real AWS
cycle on it. This is NOT the full-fidelity production stride.

INPUT STAGING (added 2026-12-15 by the SDC): stage_inputs() copies every
s3:// file the input manifest lists to local disk (STAGING_DIR) once,
and the run reads a local manifest copy pointing at those copies.
Without it, every open of an s3:// path goes through cloudpathlib, which
downloads the WHOLE object to a fresh temporary cache -- and every tile
runs in its own run_dev_step1.py subprocess with its own empty cache, so
each tile re-downloaded the RAD-4CH and the camera L1B (87 GB for the
2026-07-12 day file), and nothing could be read lazily.

OVERRIDABLE VIA ENVIRONMENT VARIABLES (added 2026-12-16, so SDC can
choose their own run size without a new image build -- same
mechanism as PROCESSING_PATH below, since the Step Function/Batch
job definition can set env vars even though it supplies no CLI flags
to this entrypoint): L2_STRIDE, L2_MAX_TILES,
L2_CAMERA_TRACK_MAX_FRAMES. Unset, each keeps its current tiny-test
default (see the constants below). For L2_MAX_TILES and
L2_CAMERA_TRACK_MAX_FRAMES, the literal value "all" (case-insensitive)
removes the cap entirely (passes no --max-tiles / no
--camera-track-max-frames flag to run_orbit.py, i.e. process
everything) -- e.g. a full-fidelity run wants L2_STRIDE=1,
L2_MAX_TILES=all, L2_CAMERA_TRACK_MAX_FRAMES=all.

Produces exactly ONE output manifest: run_orbit.py's own main()
already does this (Manifest.output_manifest_from_input_manifest(...)
.add_files(...).write(...), the same pattern Hong's main_cam_l2.py
used on its own earlier, successful AWS run) -- nothing extra needed
here for that part.

ERA5/BRDF FALLBACK (added 2026-12-12, before the first real AWS
trigger, per Sebastian -- "Let's do B"): classify_manifest_files()
REQUIRES an era5 role and raises ValueError with no fallback if it's
missing; brdf_land is optional there but falls through to a
DIFFERENT static default if absent. Per Matt Watwood/SDC's reply
(data/aws_test_ancillary/README.md), ERA5 and VIIRS BRDF are NOT
manifestable on SDC's side yet, so the real manifest a live
Step-Function trigger auto-generates (cam_l1b/rad_l1b only) is
expected to lack both roles entirely -- which would otherwise crash
the container before ever touching S3/IAM, the exact unknowns this
first AWS test exists to probe. ensure_baked_ancillary_roles() below
checks for each role using the SAME matching rules as
classify_manifest_files() and, only if a role is genuinely missing,
writes an augmented copy of the manifest (never mutates the
original, which may be a read-only mount) pointing the missing
role(s) at this image's own baked-in copies
(/app/data/aws_test_ancillary/...). It prints plainly whenever it
does this, so the run's own log says definitively whether the real
SDC-generated manifest already carried era5/brdf_land or not --
exactly the thing nobody can currently answer without a real trigger
(see docs/DOCKER.md "Still open"). A no-op, with nothing printed,
whenever both roles are already present -- i.e. every local test run
so far.
"""
import json
import os
import sys
import time

# Handles both a local filesystem path and a real s3:// URI
# transparently -- the real Step-Function invocation hands us the
# manifest as an s3:// path, which plain open() cannot read (found
# 2026-12-13, first real AWS trigger).
from cloudpathlib import AnyPath, S3Path

def _env_int_or_uncapped(name, default):
    """Read an integer-valued env var, allowing an explicit "all"/"none"
    (case-insensitive) to mean "no cap" (returns None). Unset -> default
    (an int). See module docstring, "OVERRIDABLE VIA ENVIRONMENT
    VARIABLES" (2026-12-16)."""
    raw = os.environ.get(name)
    if raw is None or raw == "":
        return default
    if raw.strip().lower() in ("all", "none"):
        return None
    return int(raw)


# Defaults match the original tiny local-dry-run sizing (see module
# docstring); override per-run via env vars, same mechanism
# PROCESSING_PATH already uses below -- no new image build needed.
AWS_TEST_STRIDE = _env_int_or_uncapped("L2_STRIDE", 56)
AWS_TEST_MAX_TILES = _env_int_or_uncapped("L2_MAX_TILES", 3)
AWS_TEST_CAMERA_TRACK_MAX_FRAMES = _env_int_or_uncapped(
    "L2_CAMERA_TRACK_MAX_FRAMES", 30)
# Tiles run at the same time, each its own subprocess, on the job's 8
# vCPUs (4 physical cores) and 60 GiB. A full-day tile peaks at ~3.5 GB;
# its work is mostly one CPU, apart from SHDOM's 4 MPI processes for
# ~5-20 s per tile. Hardcoded (added 2026-12-16 by the SDC), not an env var.
AWS_TEST_TILE_WORKERS = 6
AWS_TEST_OUT_DIR = "/app/output_l2/orbit_run_aws_test"

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))

# Baked-in copies this image already carries -- see
# data/aws_test_ancillary/README.md. Used only as a fallback when the
# manifest we're handed doesn't already classify to these roles.
BAKED_ERA5_PATH = "/app/data/aws_test_ancillary/era5.nc"
BAKED_BRDF_LAND_PATH = "/app/data/aws_test_ancillary/VJ143C1.A2026193.002.2026201223040.h5"

# Where to write an augmented manifest copy, if one is needed --
# never the original (it may be a read-only mount, e.g. manifest_in
# in every local test script, or however SDC stages it for real).
_SCRATCH_DIR = "/tmp/run_aws_entrypoint_scratch"

# Local copies of the manifest's input files (see INPUT STAGING above). On
# AWS Batch (Fargate) this is the task's ephemeral storage -- sized for a
# full day of camera L1B by the SDC (200 GiB for l2-cf-cam).
STAGING_DIR = "/tmp/cf_cam_inputs"


def _is_era5(filename):
    base = os.path.basename(filename)
    return "ERA5" in filename.upper() or (base.endswith(".nc") and "_L1B_" not in base)


def _is_brdf_land(filename):
    base = os.path.basename(filename)
    return base.startswith("VJ143") or base.startswith("VNP43")


def _entry_path(entry):
    """A manifest file entry is either a bare path string (the
    current libera-utils schema -- confirmed 2026-12-13 to be what a
    real Step-Function trigger's SDC-generated manifest actually
    uses) or an older {"filename": ..., "checksum": ...} dict (what
    this repo's own build_input_manifest.py still produces locally --
    see docs/AWS_ACCESS.md, still needs updating). Handle both until
    that script catches up to the new schema."""
    return entry["filename"] if isinstance(entry, dict) else entry


def _with_path(entry, path):
    """The same manifest entry, pointing at `path` instead."""
    if isinstance(entry, dict):
        return dict(entry, filename=path)
    return path


def stage_inputs(manifest_path, staging_dir=STAGING_DIR):
    """Copy every s3:// file the manifest lists into staging_dir, once,
    and return the path of a manifest copy in _SCRATCH_DIR that points at
    the local copies. Local entries are left as they are. Returns
    manifest_path unchanged when it lists no s3:// file."""
    with AnyPath(manifest_path).open() as f:
        manifest = json.load(f)
    files = manifest.get("files", [])
    if not any(_entry_path(e).startswith("s3://") for e in files):
        return manifest_path
    os.makedirs(staging_dir, exist_ok=True)
    # More parallel, larger parts than boto3's defaults (10 threads, 8 MB),
    # for the 80+ GB camera L1B day file.
    from boto3.s3.transfer import TransferConfig
    from cloudpathlib import S3Client
    client = S3Client(boto3_transfer_config=TransferConfig(
        multipart_chunksize=64 * 1024 ** 2, max_concurrency=32))
    print("=== run_aws_entrypoint.py: staging the manifest's S3 inputs "
          "to %s ===" % staging_dir)
    staged = []
    for entry in files:
        path = _entry_path(entry)
        if not path.startswith("s3://"):
            staged.append(entry)
            continue
        local = os.path.join(staging_dir, os.path.basename(path))
        t0 = time.monotonic()
        S3Path(path, client=client).download_to(local)
        size_gb = os.path.getsize(local) / 1e9
        dt = time.monotonic() - t0
        print("  %s: %.2f GB in %.0f s (%.0f MB/s)"
              % (os.path.basename(path), size_gb, dt, 1000.0 * size_gb / max(dt, 1e-3)))
        staged.append(_with_path(entry, local))
    manifest["files"] = staged
    # Same basename: ManifestFilename rejects any prefix or suffix (see
    # ensure_baked_ancillary_roles() below).
    os.makedirs(_SCRATCH_DIR, exist_ok=True)
    out_path = os.path.join(_SCRATCH_DIR, os.path.basename(str(manifest_path)))
    with open(out_path, "w") as f:
        json.dump(manifest, f)
    return out_path


def ensure_baked_ancillary_roles(manifest_path):
    """Return a manifest path guaranteed to classify to an era5 role
    (required) and a brdf_land role (optional, but made explicit here
    too so this test exercises the SAME baked-ancillary path our
    local tests already validated, not the OTHER static BRDF
    default). See this module's docstring for why. Returns
    manifest_path unchanged if both roles are already present."""
    # AnyPath transparently supports both a local filesystem path
    # (every local test so far) and a real s3:// URI (what a live
    # Step-Function trigger actually supplies) -- plain open()
    # only handled the former and crashed with FileNotFoundError
    # on the first real AWS run, 2026-12-13.
    with AnyPath(manifest_path).open() as f:
        manifest = json.load(f)
    files = manifest.get("files", [])

    have_era5 = any(_is_era5(_entry_path(e)) for e in files)
    have_brdf = any(_is_brdf_land(_entry_path(e)) for e in files)
    if have_era5 and have_brdf:
        return manifest_path

    # Match whichever entry style this particular manifest already
    # uses when appending the baked-in fallback paths.
    use_dict_entries = any(isinstance(e, dict) for e in files)

    missing = []
    if not have_era5:
        files.append({"filename": BAKED_ERA5_PATH, "checksum": "0" * 32} if use_dict_entries else BAKED_ERA5_PATH)
        missing.append("era5")
    if not have_brdf:
        files.append({"filename": BAKED_BRDF_LAND_PATH, "checksum": "0" * 32} if use_dict_entries else BAKED_BRDF_LAND_PATH)
        missing.append("brdf_land")
    manifest["files"] = files

    os.makedirs(_SCRATCH_DIR, exist_ok=True)
    # NOT an "augmented_"-prefixed name -- libera_utils.io.filenaming
    # .ManifestFilename validates the FILENAME itself against
    # ^LIBERA_(INPUT|OUTPUT)_MANIFEST_<26-char ULID>\.json$, rejecting
    # any prefix/suffix (hit this exact trap once before, see
    # docs/DOCKER.md 2026-12-10; repeated it here 2026-12-13). The
    # scratch directory alone already keeps this from colliding with
    # or mutating the original manifest, so the same basename is fine.
    out_path = os.path.join(_SCRATCH_DIR, os.path.basename(manifest_path))
    with open(out_path, "w") as f:
        json.dump(manifest, f)
    print("=== run_aws_entrypoint.py: input manifest was missing role(s) "
          "%s -- this is the REAL question this test exists to answer "
          "(expected if SDC's Step Function only auto-stages cam_l1b/"
          "rad_l1b, per Matt Watwood's reply). Augmented a COPY with "
          "this image's own baked-in ancillary paths and wrote it to "
          "%s -- the original manifest at %s was left untouched. ==="
          % (missing, out_path, manifest_path))
    return out_path


def main():
    if len(sys.argv) != 2 or not sys.argv[1]:
        sys.exit(
            "usage: run_aws_entrypoint.py <input-manifest-path>\n"
            "(expects exactly one bare positional argument -- the "
            "input manifest path. The Step Function is expected to "
            "supply this by overriding this image's Docker CMD at "
            "launch, same convention as Hong's L2a main_cam_l2.py; "
            "see this file's module docstring.)"
        )
    manifest_path = ensure_baked_ancillary_roles(stage_inputs(sys.argv[1]))

    sys.path.insert(0, _THIS_DIR)
    import run_orbit  # noqa: E402  (path must be set up first)

    sys.argv = [
        "run_orbit.py",
        "--input-manifest", manifest_path,
        "--out-dir", AWS_TEST_OUT_DIR,
        "--stride", str(AWS_TEST_STRIDE),
        "--tile-workers", str(AWS_TEST_TILE_WORKERS),
    ]
    # L2_MAX_TILES / L2_CAMERA_TRACK_MAX_FRAMES may be set to "all"
    # (-> None here) to mean "no cap" -- in that case omit the flag so
    # run_orbit.py falls back to its own uncapped default.
    if AWS_TEST_MAX_TILES is not None:
        sys.argv += ["--max-tiles", str(AWS_TEST_MAX_TILES)]
    if AWS_TEST_CAMERA_TRACK_MAX_FRAMES is not None:
        sys.argv += ["--camera-track-max-frames",
                      str(AWS_TEST_CAMERA_TRACK_MAX_FRAMES)]
    print("=== run_aws_entrypoint.py: launching run_orbit.py with %r ==="
          % (sys.argv[1:],))
    run_orbit.main()


if __name__ == "__main__":
    main()
