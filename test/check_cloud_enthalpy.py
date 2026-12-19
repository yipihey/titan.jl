"""Compare reconstructed TDC power against a contiguous cloud_contrast.jl replay."""
import argparse
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_enthalpy import measure, snapshot


def verify(root, path, last, face, first=1):
    if not 1 <= first <= last:
        raise ValueError("Need an interval of accepted steps")
    count = unresolved = 0
    worst = 0.
    selected = []
    with path.open() as stream:
        rows = csv.DictReader(stream)
        for step in range(first,last+1):
            snap = snapshot(root,step)
            for i in range(1,len(snap.mass)):
                ref = next(rows)
                data = measure(snap,i)
                if (int(ref["step"]) != step or int(ref["zone"]) != i or
                        float(ref["time_s"]) != snap.time or
                        float(ref["r_cm"]) != data["radius_cm"] or
                        float(ref["speed"]) != data["speed_cm_s"]):
                    raise ValueError(f"Misaligned replay at {step}, {i}")
                exact = float(ref["flux"]) * 4 * math.pi * data["radius_cm"]**2
                scaled = abs(exact-data["power_erg_s"])/data["error_erg_s"]
                if not scaled <= 1:
                    raise ValueError(f"Power outside rounding bound at {step}, {i}")
                worst = max(worst,scaled)
                count += 1
                unresolved += data["contrast"] is None
                if i == face:
                    selected.append(dict(step=step, **data,
                        replay_flux=ref["flux"], delta=ref["delta"], cp=ref["cp"],
                        theta=ref["theta"], deficit=ref["deficit"]))
    if len(selected) != last-first+1:
        raise ValueError("Missing requested face")
    print(f"checked={count} unresolved={unresolved} max_error_over_bound={worst}",file=sys.stderr)
    return selected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("path",type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("face",type=int)
    parser.add_argument("--first",type=int,default=1)
    data = verify(**vars(parser.parse_args()))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(data[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
