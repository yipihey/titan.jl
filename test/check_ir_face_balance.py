"""Reconstruct signed IR flux contributions on a fixed Run 99 window."""
from decimal import Decimal, localcontext
from math import fsum, isfinite
from pathlib import Path
import sys

from check_central_energy import STAGES
from check_hot_background import A_RAD, fluxes as boundary
from check_ir_projection import inspect, weights
from check_precision_defect import checkpoint, checkpoint_config, fluxes, peaks, read, records, save
from cloud_ledger_balance import consistent
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check

FACES = range(26, 41)
PATHS = dict(adaptive=2, grid2=4, grid4=8)
BATH = A_RAD*54.5**4


def split(r, rad):
    lo, hi = rad["flux_tie_lo"], rad["flux_tie_hi"]
    t = min(1., max(0., (r["depth"]-lo)/(hi-lo)))
    w = 1-t*t*t*(10+t*(-15+6*t))
    check(w == r["tie"] and 0 <= w <= 1 and r["tau"] > 0, "Incorrect weight")
    d = (1-w)*r["tau"] + w
    f = r["comoving"]
    # Reassemble the two rows independently in flux units. The solver
    # does these operations in acceleration and power units instead.
    terms = [r["inertia"], -r["gradient"], r["tau"]*f, r["lab"], -r["angular"]]
    expected = (1-w)*fsum(terms[:3]) + w*fsum(terms[3:])
    scale = fsum(map(abs, terms))
    consistent(expected, r["residual"], scale, 64)
    # Two hemispheres of at most one ring per shell, plus the shift.
    consistent(r["before"]+r["shift"], r["mean"], max(BATH,r["mean"],r["before"]),
               2*int(r["face"])+4)
    a, b = w/d, (1-w)/d
    pieces = dict(pressure=b*r["gradient"], inertia=-b*r["inertia"],
                  frame=-a*(r["lab"]-f), residual=r["residual"]/d,
                  steady=a*r["stationary"], memory=a*(r["unshifted"]-r["stationary"]),
                  projection=a*(r["angular"]-r["unshifted"]))
    consistent(fsum(pieces.values()), f, scale/d+fsum(map(abs,pieces.values())), 80)
    return dict(flux=f, **pieces, absolute=a*(r["absolute"]-r["angular"]),
                dark=a*(r["dark"]-r["angular"]), shell32=a*(r["angular"]-r["without32"]),
                gains=a*(r["angular"]-r["raw"]), half=a*(r["half"]-r["angular"]),
                half_clean=a*(r["half_unshifted"]-r["unshifted"]),
                limit_change=a*(r["longer"]-r["stationary"]))


def audit(root, data, out):
    check(__debug__, "Run with Python assertions enabled")
    window = root/"window"
    source = data/"source"
    for folder, start, end in ((source,1550,1551),(window,1551,1556)):
        pinned_provenance(folder, folder/"pin/prefix.sha256", range(start,end+1))
    first = checkpoint(window,1551)
    check(first.read_bytes()==checkpoint(source,1551).read_bytes(),"Seed checkpoint mismatch")
    cfg, start, initial = read(first, precise=True)
    _, stop, _ = read(checkpoint(window,1556), precise=True)
    with localcontext() as ctx:
        ctx.prec = 90
        seed = inspect(data/"seed/projection-1551.h5", first, weights(initial["r"]), Decimal(BATH), 1551)
    reconstruct(root, data/"flux.csv", out, PATHS, 1552, cfg, initial, start, stop,
                lambda name, step: data/name/f"tr-{step}.h5")
    save(out/"seed.csv",[seed])


def reconstruct(root, table, out, paths, first_step, cfg, initial, start, stop, stage_file,
                *, native_window=False, probe=33):
    """Verify the face rows against the recorded two-stage solution on each path."""
    rad = checkpoint_config(cfg)["radiation"]
    raw = iter(records(table))
    edge = boundary(table.with_suffix(".csv.surface.csv"), list(paths.values()), dict(radius_cm=initial["r"][-1]))
    surfaces = iter(edge)
    comparison, results = {}, {}
    stages = []
    for name, parts in paths.items():
        folder = root/(f"bins-{parts}" if native_window else name)
        sequence = list(records(folder/("steps.csv" if native_window else "sequence.csv")))
        check(len(sequence)==parts,"Unexpected step count")
        prefix = "step" if native_window else "trial"
        comparison[name] = fluxes(initial,folder,sequence,stage_files=native_window,endpoint_prefix=prefix)
        recorded = iter(()) if native_window else iter(records(folder/"stage.csv"))
        history = {face:[] for face in FACES}
        clock, prev = start, initial
        for step, item in enumerate(sequence,first_step):
            dt = float(item["dt_s"])
            clock = clock_after(clock,dt)
            c, _, mid = read(stage_file(name,step), precise=True)
            d, end, last = read(folder/f"{prefix}-{step}.h5", precise=True)
            check(c==d==cfg and clock==end and int(item["step"])==step and
                  prev["r"]==mid["r"]==last["r"], "Wrong stage sequence")
            if not native_window:
                for tr in mid["F_1"]:
                    check(tr==float(next(recorded)["tr"]),"Different intermediate state")
            for j,(factor,weight) in enumerate(STAGES,1):
                seconds = dt*factor*weight
                surface = next(surfaces)
                def flux(i):
                    return (prev["F_1"][i]+mid["F_1"][i])/2 if j==1 else last["F_1"][i]
                check(surface["seconds"]==seconds and surface["comoving"]==flux(-1)
                      and 0<=surface["inverse_error"]<=8*sys.float_info.epsilon
                      and surface["band_edge"]==0, "Surface mismatch")
                # The total-intensity sum can lose precision on the scale
                # of the incident hemisphere, even when the net is tiny.
                consistent(surface["angular"],surface["absolute"],surface["incident"],
                           len(initial["E_1"]))
                for face in FACES:
                    row = next(raw)
                    check(row.pop("name")==name, "Wrong path")
                    r = {k:float(v) for k,v in row.items()}
                    check(all(map(isfinite,r.values())), "Nonfinite flux input")
                    check((r["step"],r["j"],r["face"],r["seconds"])==(step,j,face,seconds)
                          and r["comoving"]==flux(face-1) and r["r_cm"]==initial["r"][face-1]
                          and r["endpoint"]==(mid if j==1 else last)["F_1"][face-1],
                          "Stage flux mismatch")
                    q = split(r,rad)
                    history[face].append((seconds,q))
                    stages.append(dict(name=name,step=step,j=j,face=face,seconds=seconds,**q))
            prev = last
        check(clock==stop and next(recorded,None) is None,"Wrong end of replay")
        for face, rows in history.items():
            duration = fsum(t for t,q in rows)
            mean = {k:fsum(t*q[k] for t,q in rows)/duration for k in rows[0][1]}
            for i,(field,values) in enumerate((("mean",mean),("last",rows[-1][1]))):
                ref = comparison[name][i][face-1]
                consistent(values["flux"],ref,max(abs(q["flux"]) for _,q in rows),8)
                results[name,face,field] = values
    check(next(raw,None) is None and next(surfaces,None) is None, "Trailing rows")
    delta = []
    for left,right in zip(paths,list(paths)[1:]):
        for face in FACES:
            for field in ("mean","last"):
                a,b = (results[n,face,field] for n in (left,right))
                delta.append(dict(left=left,right=right,face=face,field=field,
                                  **{k:b[k]-a[k] for k in a}))
    out.mkdir()
    save(out/"surface.csv",edge)
    save(out/"terms.csv",stages)
    save(out/"differences.csv",delta)
    save(out/"sensitivity.csv",sensitivity(stages,edge,paths,probe))
    save(out/"flux_refinement.csv",peaks(cfg,initial,comparison,list(paths),interior=False))
    return comparison


def sensitivity(stages,edge,paths,probe=33):
    for name, parts in paths.items():
        s = [row for row in edge if row["parts"]==parts]
        f = [row for row in stages if row["name"]==name and row["face"]==probe]
        yield dict(name=name, count=len(s), min_net=min(r["net"] for r in s),
                   max_net=max(r["net"] for r in s), min_ratio=min(r["min_ratio"] for r in s),
                   max_mismatch=max(abs(r["mismatch"]) for r in s),
                   max_inverse_error=max(r["inverse_error"] for r in s),
                   max_surface_absolute=max(abs(r["absolute"]-r["angular"]) for r in s),
                   max_surface_dark_residual=max(abs(r["dark"]-r["angular"]-r["incident"]) for r in s),
                   **{f"max_{probe}_"+k:max(abs(r[k]) for r in f)
                      for k in ("absolute","dark","limit_change","residual")})


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
