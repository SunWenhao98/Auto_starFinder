"""Estimate one sensor-oriented flat-field profile per imaging round and channel."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
import tifffile


ROUND_ROLES = {"ref", "IF", "seqE"}
DEFAULT_SIGMA = 64.0
PROJECTIONS = ("max", "mean")


def _normalise_profile(image, source):
    if image.ndim != 2 or not np.isfinite(image).all() or np.any(image <= 0):
        raise ValueError(f"Expected a finite, positive YX flat-field profile: {source}")
    profile = (image / image.mean(dtype=np.float64)).astype(np.float32)
    if not np.isfinite(profile).all() or np.any(profile <= 0):
        raise ValueError(f"Flat-field profile cannot be represented as positive float32: {source}")
    return profile


def load_flat_field(path):
    """Read a YX TIFF profile and normalize its sensor gain to mean one."""
    return _normalise_profile(tifffile.imread(path), path)


def _read_fov_stack(path):
    """Read one grayscale FOV as ZYX; a YX image becomes a single plane."""
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        if series.axes == "YX":
            return series.asarray()[np.newaxis]
        if series.axes in {"ZYX", "QYX", "IYX"}:
            # Plain multi-page grayscale TIFF may label its page axis Q or I.
            return series.asarray()
        raise ValueError(f"Expected grayscale YX or ZYX TIFF at {path}, got {series.axes}")


def estimate_flat_fields(paths, sigma=DEFAULT_SIGMA, projections=("max",)):
    """Average one z projection per FOV, then smooth and normalize in the sensor frame.

    max (the MIP) suits the MIP mosaic. mean stays proportional to the illumination, so it
    suits single slices and the 3D stack, where the MIP of a sparse channel flattens the
    profile. Each FOV is read once; returns {projection: profile}.
    """
    projections = tuple(dict.fromkeys(projections))
    if not projections or not set(projections) <= set(PROJECTIONS):
        raise ValueError(f"Projections must be among {', '.join(PROJECTIONS)}: {projections}")
    totals = dict.fromkeys(projections)
    count = 0
    for count, path in enumerate(paths, start=1):
        stack = _read_fov_stack(path)
        for name, total in totals.items():
            if name == "max":
                plane = np.max(stack, axis=0).astype(np.float64)
            else:
                plane = np.mean(stack, axis=0, dtype=np.float64)
            if total is None:
                totals[name] = plane
            elif plane.shape != total.shape:
                raise ValueError(f"TIFF shape {plane.shape} does not match {total.shape}: {path}")
            else:
                total += plane

    if count == 0:
        raise ValueError("Flat-field estimation requires at least one source TIFF")
    return {
        name: _normalise_profile(
            gaussian_filter(total / count, sigma=sigma), f"pooled FOV {name} projections"
        )
        for name, total in totals.items()
    }


def estimate_flat_field(paths, sigma=DEFAULT_SIGMA, projection="max"):
    """Profile from one z projection per FOV; see estimate_flat_fields."""
    return estimate_flat_fields(paths, sigma=sigma, projections=(projection,))[projection]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input_manifest", required=True, type=Path,
        help="CSV columns round,channel,source_tiff. Relative TIFF paths resolve from the CSV directory.",
    )
    parser.add_argument("--output_dir", required=True, type=Path, help="New directory for profiles and profiles.csv.")
    parser.add_argument("--sigma", type=float, default=DEFAULT_SIGMA, help="Gaussian smoothing sigma in sensor pixels.")
    parser.add_argument(
        "--slice_projection", choices=("none", "mean"), default="none",
        help=(
            "mean also writes a profile from each FOV's mean over z, for the single-slice and "
            "3D mosaics (profiles.csv column slice_profile_tif); none keeps them on the MIP profile."
        ),
    )
    args = parser.parse_args()
    slice_profiles = args.slice_projection != "none"

    input_manifest = args.input_manifest.resolve(strict=True)
    groups = {}
    with input_manifest.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            role = row["round"].strip()
            channel = row["channel"].strip()
            if role not in ROUND_ROLES or Path(channel).name != channel or channel in {"", ".", ".."}:
                raise ValueError(f"Invalid flat-field round or channel: {role!r}, {channel!r}")
            path = (input_manifest.parent / row["source_tiff"].strip()).resolve(strict=True)
            paths = groups.setdefault((role, channel), {})
            if path in paths:
                raise ValueError(f"Repeated FOV for {role}/{channel}: {path}")
            paths[path] = None
    if not groups:
        raise ValueError(f"No source TIFFs listed in {input_manifest}")

    output_dir = args.output_dir.absolute()
    output_dir.mkdir(parents=True)
    output_dir = output_dir.resolve(strict=True)
    print(f"Source manifest: {input_manifest}")
    print(f"Output directory: {output_dir}")
    print(f"Gaussian sigma: {args.sigma:g} sensor pixels")
    print(f"Slice projection: {args.slice_projection}")

    # MIP profiles go to <role>/<channel>.tif, slice profiles to <projection>_projection/<role>/.
    layout = {"max": output_dir}
    if slice_profiles:
        layout[args.slice_projection] = output_dir / f"{args.slice_projection}_projection"
    profiles = []
    for (role, channel), paths in groups.items():
        print(f"Estimating {role}/{channel} from {len(paths)} FOV TIFFs")
        estimated = estimate_flat_fields(paths, sigma=args.sigma, projections=tuple(layout))
        row = [role, channel]
        for projection, root in layout.items():
            profile = estimated[projection]
            profile_path = root / role / f"{channel}.tif"
            profile_path.parent.mkdir(parents=True, exist_ok=True)
            tifffile.imwrite(profile_path, profile, photometric="minisblack")
            row.append(profile_path)
            print(
                f"Wrote {projection} over z: {profile_path}, "
                f"gain min={profile.min():.4g}, max={profile.max():.4g}"
            )
        profiles.append(row)

    profile_manifest = output_dir / "profiles.csv"
    with profile_manifest.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("round", "channel", "profile_tif") + (("slice_profile_tif",) if slice_profiles else ()))
        writer.writerows(profiles)
    print(f"Profile manifest: {profile_manifest}")


if __name__ == "__main__":
    main()
