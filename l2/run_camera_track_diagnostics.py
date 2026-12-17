#!/usr/bin/env python3
"""Standalone CLI for camera_track_diagnostics() (added 2026-12-10, Sebastian's
request to check DITL3 CT data), with no dependency on an input manifest,
RAD-4CH, or ERA5 -- camera_track_diagnostics() only ever reads the camera
L1B file, so a full run_orbit.py pass (which also builds the whole-orbit
track from the radiometer file and runs the RT-tile loop) is unnecessary
overhead when all that's wanted is the exposure-gap/stripe-width/
image-to-image-distance diagnostic on its own, against whichever camera
L1B granule is on hand.

Usage:
    python l2/run_camera_track_diagnostics.py \\
        --cam-l1b /path/to/LIBERA_L1B_CAM_....nc \\
        --out-dir l2/data/some_output_dir
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_tile_rt  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cam-l1b", required=True,
                   help="path to a camera L1B NetCDF granule, local or "
                        "s3://... (manifest not needed -- this reads only "
                        "the one file).")
    p.add_argument("--out-dir", required=True,
                   help="directory to write camera_track_diagnostics.csv/"
                        ".png and camera_track_batch_timing.csv into "
                        "(created if missing).")
    p.add_argument("--first-frame", type=int, default=0)
    p.add_argument("--max-frames", type=int, default=None,
                   help="None (default) processes the whole granule.")
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--window-su", type=int, default=20,
                   help="Real pixels on the +index side of each frame's "
                        "own true boresight, along whichever raw FPA axis "
                        "best matches the local ground-track bearing, "
                        "that the linear-fit width calculation "
                        "extrapolates to -- default 20 matches the "
                        "camera's own CURRENT nadir-stripe table value "
                        "(wfov_tbl_su_nadir, docs/wfov_tables/"
                        "icie_tbl_wfov_stripe.csv). Pass 24 to test "
                        "Sebastian's proposed su=24 table change.")
    p.add_argument("--window-sd", type=int, default=20,
                   help="Same as --window-su but for the -index side -- "
                        "default 20 matches wfov_tbl_sd_nadir. Pass 25 to "
                        "test Sebastian's proposed sd=25 table change.")
    p.add_argument("--frame-batch", type=int, default=50)
    args = p.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    records, batch_timing = run_tile_rt.camera_track_diagnostics(
        args.cam_l1b, first_frame=args.first_frame, max_frames=args.max_frames,
        stride=args.stride, window_su=args.window_su, window_sd=args.window_sd,
        frame_batch=args.frame_batch, verbose=True)

    batch_csv = run_tile_rt.write_camera_track_batch_timing_csv(
        batch_timing, os.path.join(args.out_dir, "camera_track_batch_timing.csv"))
    print("Wrote %s" % batch_csv)

    if records:
        csv_path = run_tile_rt.write_camera_track_diagnostics_csv(
            records, os.path.join(args.out_dir, "camera_track_diagnostics.csv"))
        png_path = run_tile_rt.plot_camera_track_diagnostics(
            records, os.path.join(args.out_dir, "camera_track_diagnostics.png"))
        print("Wrote %s, %s" % (csv_path, png_path))

        widths = [r["stripe_width_km"] for r in records if r["stripe_width_km"] is not None]
        gaps = [r["gap_or_overlap_km"] for r in records if r["gap_or_overlap_km"] is not None]
        dists = [r["image_to_image_km"] for r in records if r["image_to_image_km"] is not None]
        if widths and gaps and dists:
            print("\n=== summary ===")
            print("stripe_width_km   [min,median,max] = [%.4f, %.4f, %.4f]"
                 % (min(widths), float(np.median(widths)), max(widths)))
            print("image_to_image_km [min,median,max] = [%.4f, %.4f, %.4f]"
                 % (min(dists), float(np.median(dists)), max(dists)))
            print("gap_or_overlap_km [min,median,max] = [%.4f, %.4f, %.4f] "
                 "(%d gap(s), %d overlap(s))"
                 % (min(gaps), float(np.median(gaps)), max(gaps),
                    sum(1 for g in gaps if g > 0), sum(1 for g in gaps if g < 0)))
    else:
        print("No usable frames -- nothing written beyond the batch-timing CSV.")


if __name__ == "__main__":
    main()
