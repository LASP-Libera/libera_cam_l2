#!/bin/bash
# Push the 4 real input files (from the current manifest) to S3 for the
# gappy AWS run. Uses --profile directly (no env-var export needed, so
# this works the same whether your login shell is tcsh or bash).
#
# Run from anywhere, after `aws sso login --profile default` has
# succeeded (step 0 below).

set -eu

PROFILE=default

echo "=== 0. Confirm SSO login is live ==="
aws sso login --profile "$PROFILE"
aws sts get-caller-identity --profile "$PROFILE"

echo ""
echo "=== 1. Check s3-utils put's real arguments (it takes a product-type"
echo "    slug AND the file -- see docs/AWS_ACCESS.md, corrected 2026-12-09) ==="
libera-utils s3-utils put -h

echo ""
echo "=== 1b. Check what's already up there before re-uploading anything ==="
echo "(Our cam/rad L1B are local DITL2 test granules -- no automatic"
echo " upstream pipeline would have staged them already, per the SDC deck,"
echo " but worth checking rather than assuming. Skip the matching put"
echo " command below for anything already present with the right name.)"
aws s3 ls "s3://libera-l2-data-stage/" --profile "$PROFILE" || true
aws s3 ls "s3://libera-l2-data-stage/RAD-4CH/2026/07/12/" --profile "$PROFILE" || true

echo ""
echo "=== 2. Upload the 4 files ==="
echo "Only l1b-rad is a CONFIRMED slug (from the SDC training deck)."
echo "Fill in the other 3 slugs from the -h output above before running"
echo "this for real -- these are placeholders:"

CAM_L1B=/Users/schmidt/projects/Libera/camera/libera-cam/data/DITL2/L1B/LIBERA_L1B_CAM_V0-3-2_20260712T001717_20260712T040151_R26281034503.nc
RAD_L1B=/Users/schmidt/projects/Libera/camera/libera-cam/data/DITL2/L1B/LIBERA_L1B_RAD-4CH_V0-7-0_20260712T001238_20260712T040726_R26281034503.nc
ERA5=/Users/schmidt/projects/Libera/camera/libera-cam/data/DITL2/ERA5/39cfa975852f21f218547a3706f8c128.nc
BRDF_LAND=/Users/schmidt/projects/libera_cam_l2/l2/data/brdf_test/VJ143C1.A2026193.002.2026201223040.h5

libera-utils s3-utils put l1b-rad       "$RAD_L1B"      --profile "$PROFILE"
libera-utils s3-utils put CAM-SLUG-TBD  "$CAM_L1B"      --profile "$PROFILE"
libera-utils s3-utils put ERA5-SLUG-TBD "$ERA5"         --profile "$PROFILE"
libera-utils s3-utils put BRDF-SLUG-TBD "$BRDF_LAND"    --profile "$PROFILE"

echo ""
echo "=== Done. Verify in the Console: https://lasp.awsapps.com/start ==="
echo "    -> libera-sdc-stage account -> your role -> S3 -> libera-l2-data-stage"
