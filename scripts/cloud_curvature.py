"""Inspect central TR-BDF2 curvature terms in a fixed-grid --convection replay.

python3 -B scripts/cloud_curvature.py RUN REFINEMENT_DIR > curvature.csv
The unshifted H2 term is a sensitivity diagnostic only.
"""
import csv
import math
from pathlib import Path
import sys

from compare_cloud_states import checkpoint_config, read
from refinement_cost import cost

GAMMA = 2 - math.sqrt(2)


def curvature(values, rtol, shift=0.0):
    """Difference of slopes on the two parts of a unit time interval."""
    a, b, c = (math.log(v + shift) for v in values)
    return (1-GAMMA)/3 * abs((c-b)/(1-GAMMA) - (b-a)/GAMMA) / rtol


def central(row, prefix):
    return tuple(float(row[prefix+"_"+key]) for key in ("rho","T","x"))


def indicators(row, previous, radius, rtol):
    start, stage, end = (central(row,k) for k in ("initial","stage","final"))
    if start != previous:
        raise ValueError("Discontinuous central state")
    rho, temp, x = zip(start,stage,end)
    if not (all(0 < v < math.inf for v in rho+temp) and all(0 <= v <= 1 for v in x)
            and 0 < rtol < math.inf):
        raise ValueError("Invalid state or tolerance")
    # Below this column neither of the core weights in ErrorControl applies.
    column = end[0]*radius
    if not 0 < column < 1:
        raise ValueError("Cannot assume unit central weight")
    return dict(column_g_cm2=column, e_rho=curvature(rho,rtol), e_T=curvature(temp,rtol),
                e_xH2=curvature(x,rtol,0.05),
                e_log_xH2=curvature(x,rtol) if min(x)>0 else None)


def report(root, out):
    trials = list(cost(root,out))  # verifies target clocks, counts and proposals
    k = trials[0]["step"]
    config, _, initial = read(root/"ck"/f"ck_{k-1:09d}.h5")
    cfg = checkpoint_config(config)
    mesh = cfg["mesh"]
    if mesh["mode"]!="eulerian" or mesh["geometry"]!="spherical" or not mesh["regular_centre"]:
        raise ValueError("Expected a fixed grid with a regular centre")
    rtol = cfg["solver"]["dterr_rtol"]
    fields = ("rho","T","x_chem_2")
    with (out/"convection.csv").open() as f, (out/"substeps.csv").open() as g:
        rows = iter(zip(csv.DictReader(f),csv.DictReader(g),strict=True))
        for trial in trials:
            n = trial["bins"]
            previous = tuple(initial[key][0] for key in fields)
            for i in range(trial["accepted"]):
                pair = next(rows,None)
                if pair is None:
                    raise ValueError("Missing substep")
                row, sub = pair
                identity = {key:row[key] for key in ("step","bins","bin","from_s","time_s","dt_used")}
                if any(sub[key]!=v for key,v in identity.items()):
                    raise ValueError("Different transport and solver histories")
                terms = indicators(row,previous,initial["r"][1],rtol)
                previous = central(row,"final")
                if previous[:2] != (float(sub["rho"]),float(sub["T"])):
                    raise ValueError("Inconsistent substep endpoint")
                estimate = float(sub["err_est"])
                if not 0 <= estimate < math.inf:
                    raise ValueError("Invalid recorded error estimate")
                yield dict(**identity,accepted_index=i+1,rtol=rtol,err_est=estimate,**terms)
            saved, t, state = read(out/f"bins-{n}.h5")
            if (saved!=config or t!=float(row["time_s"]) or state["r"]!=initial["r"] or
                    previous!=tuple(state[key][0] for key in fields)):
                raise ValueError("Inconsistent trial checkpoint")
        if next(rows,None) is not None:
            raise ValueError("Unreported substeps")


if __name__ == "__main__":
    data = list(report(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
