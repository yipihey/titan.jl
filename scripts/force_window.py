"""Face force and timescale audit from saved, fixed-grid cloud profiles.

Usage: python3 force_window.py RUN FIRST_STEP LAST_STEP > force-window.csv
"""
import csv
import json
import math
from pathlib import Path
import struct
import sys

G = 6.67430e-8  # cm^3 g^-1 s^-2, src/Constants.jl
TERMS = ("gravity", "pressure", "radiation", "viscosity", "advection", "net")


def measure(fields, step, fraction):
    # These dimensionless force ratios use radii and masses in solar units.
    # The dual mass is half the sum of the two neighbouring shell masses.
    rho = fields["logrho"]
    edge = next((i for i, v in enumerate(rho) if v < rho[0] + math.log10(fraction)), None)
    if edge is None:
        raise ValueError("No threshold crossing in profile")
    # Exclude the last interface where the density crosses the threshold.
    faces = range(edge-1)
    if not faces:
        raise ValueError("Density contour unresolved")
    masses = [0.] + [10**v for v in fields["logm_o"]]
    radii = [10**v for v in fields["logr_o"]]
    weights = [0.5*(masses[i+2]-masses[i])*radii[i] for i in faces]
    if not all(math.isfinite(w) and w > 0 for w in weights):
        raise ValueError("Nonpositive dual weight")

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
    density = float(step["rho_c"])
    if not (math.isfinite(density) and density > 0):
        raise ValueError("Invalid central density")
    tff = math.sqrt(3*math.pi/(32*G*density))
    return dict(step=int(step["step"]),time_s=step["t_s"],dt_s=step["dt_s"],t_ff_s=tff,
                dt_over_t_ff=float(step["dt_s"])/tff,rho_c=step["rho_c"],T_c=step["T_c"],
                fraction=fraction,core_shells=edge,outer_mass_solar=masses[edge],max_mach=max(fields["cv_mach"][:edge]),
                **ratios,net_absolute=moment("net",abs)/scale,closure=gap)


def frames_for_steps(path, start, stop):
    if start < 1 or start > stop:
        raise ValueError("Expected an inclusive interval of accepted steps")
    root = path/"export"
    meta = json.loads((root/"frames.json").read_bytes())
    with (root/"perf.csv").open() as perf:
        steps = {int(s["step"]): s for s in csv.DictReader(line for line in perf if line.endswith("\n"))}
    idx = meta["scalars"].index("step")
    frames = {f["s"][idx]: f for f in meta["frames"]}
    if len(frames) != len(meta["frames"]):
        raise ValueError("Repeated frame")
    with (root/"frames.f32").open("rb") as data:
        for i in range(start,stop+1):
            f = frames[i]
            data.seek(f["off"])
            record = struct.Struct("<%df" % f["n"])
            fields = {name:record.unpack(data.read(record.size)) for name, _ in meta["fields"]}
            t = f["s"][meta["scalars"].index("time_s")]
            if t != float(steps[i]["t_s"]):
                raise ValueError("Inconsistent step time")
            yield fields, steps[i]


def main(path, start, stop):
    out = None
    for fields, step in frames_for_steps(path, start, stop):
        for fraction in (0.25,0.5,0.75):
            row = measure(fields,step,fraction)
            if out is None:
                out = csv.DictWriter(sys.stdout,fieldnames=row.keys(),lineterminator="\n")
                out.writeheader()
            out.writerow(row)


if __name__ == "__main__":
    main(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
