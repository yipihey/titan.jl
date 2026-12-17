"""Face force and timescale audit from saved, fixed-grid cloud profiles.

Usage: python3 force_window.py RUN FIRST_STEP LAST_STEP [--shells N [N ...]] > force-window.csv
"""
import argparse
import csv
import json
import math
from pathlib import Path
import struct
import sys

from cloud_prefix import performance_clock

G = 6.67430e-8  # cm^3 g^-1 s^-2, src/Constants.jl
TERMS = ("gravity", "pressure", "radiation", "viscosity", "advection", "net")


def moment_ratios(fields, weights):
    """Normalize weighted moments by inward gravity on the same faces."""
    if not all(math.isfinite(w) and w > 0 for w in weights):
        raise ValueError("Nonpositive dual weight")

    faces = range(len(weights))
    def moment(term, fn=float):
        return math.fsum(w*fn(fields["mom_"+term][i]) for i, w in enumerate(weights))

    scale = -moment("gravity")
    if not (math.isfinite(scale) and scale > 0):
        raise ValueError("Nonpositive gravity moment")
    ratios = {term: moment(term)/scale for term in TERMS}
    if not all(map(math.isfinite, ratios.values())):
        raise ValueError("Missing force terms")
    # Float32 storage rounds each signed acceleration separately. Use the
    # pre-rounded total for net, retaining cancellation in the hydro solve.
    gap = abs(math.fsum(ratios[k] for k in TERMS[:-1])-ratios["net"])
    bound = 2**-24 * math.fsum(moment(k,abs)/scale for k in TERMS)
    if gap > bound/(1-2**-24):
        raise ValueError("Inconsistent momentum decomposition")
    return scale, dict(**ratios,net_absolute=moment("net",abs)/scale,closure=gap)


def measure(fields, step, fraction=None, *, shells=None):
    """Integrate over faces with both adjacent shells inside the selected region."""
    # These dimensionless force ratios use radii and masses in solar units.
    # The dual mass is half the sum of the two neighbouring shell masses.
    rho = fields["logrho"]
    if (fraction is None) == (shells is None):
        raise ValueError("Select one density contour or shell count")
    if shells is None:
        if not 0 < fraction <= 1 or not all(map(math.isfinite, rho)):
            raise ValueError("Invalid density contour or profile")
        threshold = rho[0] + math.log10(fraction)
        shells = next((i for i, v in enumerate(rho) if v < threshold), None)
        if shells is None:
            raise ValueError("No threshold crossing in profile")
    if not 2 <= shells <= len(rho):
        raise ValueError("Need at least two resolved shells within the grid")
    faces = range(shells-1)
    masses = [0.] + [10**v for v in fields["logm_o"]]
    radii = [10**v for v in fields["logr_o"]]
    weights = [0.5*(masses[i+2]-masses[i])*radii[i] for i in faces]
    _, ratios = moment_ratios(fields, weights)
    density = float(step["rho_c"])
    if not (math.isfinite(density) and density > 0):
        raise ValueError("Invalid central density")
    tff = math.sqrt(3*math.pi/(32*G*density))
    return dict(step=int(step["step"]),time_s=step["t_s"],dt_s=step["dt_s"],t_ff_s=tff,
                dt_over_t_ff=float(step["dt_s"])/tff,rho_c=step["rho_c"],T_c=step["T_c"],
                fraction=fraction,core_shells=shells,outer_mass_solar=masses[shells],max_mach=max(fields["cv_mach"][:shells]),
                **ratios)


def saved_frames(path, start, stop, *, precise=False):
    """Read full frames. With precise=True return the (high, low) time pair."""
    if start < 0 or start > stop:
        raise ValueError("Expected an inclusive interval of snapshots")
    root = path/"export"
    meta = json.loads((root/"frames.json").read_bytes())
    idx = meta["scalars"].index("step")
    hi = meta["scalars"].index("time_s")
    lo = meta["scalars"].index("time_lo_s") if "time_lo_s" in meta["scalars"] else None
    frames = {f["s"][idx]: f for f in meta["frames"]}
    if len(frames) != len(meta["frames"]):
        raise ValueError("Repeated frame")
    with (root/"frames.f32").open("rb") as data:
        for i in range(start,stop+1):
            f = frames[i]
            data.seek(f["off"])
            record = struct.Struct("<%df" % f["n"])
            fields = {name:record.unpack(data.read(record.size)) for name, _ in meta["fields"]}
            t = f["s"][hi]
            if precise:
                t = (t,f["s"][lo] if lo is not None else 0.)
            yield i, t, fields


def frames_for_steps(path, start, stop):
    if start < 1 or start > stop:
        raise ValueError("Expected an inclusive interval of accepted steps")
    root = path/"export"
    with (root/"perf.csv").open() as perf:
        steps = {int(s["step"]): s for s in csv.DictReader(line for line in perf if line.endswith("\n"))}
    for i, t, fields in saved_frames(path, start, stop, precise=True):
        if t != performance_clock(steps[i]):
            raise ValueError("Inconsistent step time")
        yield fields, steps[i]


def windows(frames, shells=None):
    grid = None
    for fields, step in frames:
        if shells is None:
            for fraction in (0.25, 0.5, 0.75):
                yield measure(fields, step, fraction)
        else:
            # Check at the precision used in the moments, including every
            # interior face. A fixed index on a moving grid changes radius.
            if grid is None:
                grid = fields["logr_o"]
            if fields["logr_o"] != grid:
                raise ValueError("Fixed-radius comparison requires the same grid")
            for count in shells:
                yield measure(fields, step, shells=count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("first", type=int)
    parser.add_argument("last", type=int)
    parser.add_argument("--shells", nargs="+", type=int,
                        help="Compare fixed inner shell counts instead of moving density contours")
    args = parser.parse_args()
    out = None
    for row in windows(frames_for_steps(args.run, args.first, args.last), args.shells):
        if out is None:
            out = csv.DictWriter(sys.stdout,fieldnames=row.keys(),lineterminator="\n")
            out.writeheader()
        out.writerow(row)


if __name__ == "__main__":
    main()
