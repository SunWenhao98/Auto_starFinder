"""Background removal of one field. usage: field.py <position>   (started by p36_if_background.py)

Every voxel keeps its raw value or becomes 0; nothing is subtracted.
<output_dir>/fields/PositionNNN/
    masks.npz    kept voxels of the three markers and the autofluorescent granules, packed bits (shape = z, y, x)
    clean.npz    per marker: max projection and one slice of the result, and the kept area of both (packed bits)
    stats.json   kept share of the voxels, time, memory
    done         written last
"""

from __future__ import annotations

import json
import resource
import sys
import time
from pathlib import Path

import numpy as np

from gate import CUT, M3, N0, Gate
from source import RUN


def main() -> None:
    position = int(sys.argv[1])
    folder = Path(RUN["output_dir"]) / "fields" / f"Position{position:03d}"
    folder.mkdir(parents=True, exist_ok=True)
    settings = json.loads(Path(RUN["settings_json"]).read_text(encoding="utf-8"))

    gate = Gate(RUN["sample"], position, settings["levels"])
    gate.granules()
    gate.Q = None  # room
    gate.expected()
    gate.ratio()
    masks = gate.masks(settings["thresholds"])
    kept = {marker: masks[marker][CUT] for marker in M3}
    np.savez_compressed(
        folder / "masks.npz",
        shape=np.array(gate.raw["DAPI"].shape),
        af=np.packbits(gate.af[CUT]),
        **{marker: np.packbits(kept[marker]) for marker in M3},
    )

    z = RUN["slice_index"] - 1
    pictures = {}
    for marker in M3:
        clean = np.where(kept[marker], gate.raw[marker], 0).astype(np.uint8)
        if clean.shape[1:] != (N0, N0):
            raise ValueError(f"unexpected field size: {clean.shape}")
        pictures[f"mip|{marker}"] = clean.max(0)
        pictures[f"z|{marker}"] = clean[z]
        pictures[f"kmip|{marker}"] = np.packbits(kept[marker].any(0))
        pictures[f"kz|{marker}"] = np.packbits(kept[marker][z])
    np.savez_compressed(folder / "clean.npz", **pictures)

    stats = {
        "position": position,
        "kept_percent": {marker: round(100 * float(kept[marker].mean()), 4) for marker in M3},
        "granule_percent": round(100 * float(gate.af[CUT].mean()), 4),
        "seconds": round(time.time() - gate.t0),
        "memory_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 1),
    }
    (folder / "stats.json").write_text(json.dumps(stats, indent=1), encoding="utf-8")
    (folder / "done").write_text(time.strftime("%F %T"), encoding="utf-8")
    print("DONE", stats, flush=True)


if __name__ == "__main__":
    main()
