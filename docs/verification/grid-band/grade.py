"""Compare fixed-count abrupt and graded z19 checkpoints at a common time."""
import csv
import json
import math
from pathlib import Path
import sys

from pair import pilot, shell_volume, verify_export


def check_inputs(base, trial):
    def metadata(root):
        p = json.loads((root/"provenance.json").read_text())
        if (root/"changes.patch").stat().st_size:
            raise ValueError("dirty input source")
        args = p["args"].copy()
        args.pop(args.index("--out")+1)
        if root == trial:
            j = args.index("--grade-log")
            if args[j+1] != "4":
                raise ValueError("expected four shells on each side")
            del args[j:j+2]
        return args,p["files"],p["julia"],p["threads"],(root/"boundary.toml").read_bytes()
    a,b = metadata(base), metadata(trial)
    if a[0] != b[0] or a[2:] != b[2:]:
        raise ValueError("different inputs or boundary")
    changed = {k for k in a[1].keys()|b[1].keys() if a[1].get(k)!=b[1].get(k)}
    if changed - {"bin/titan","scripts/experiment.jl","src/experiments/ABN02.jl"}:
        raise ValueError(f"different solver or data: {changed}")


def project(data, faces):
    # Sum masses independently of stored cumulative mass. Avoid interpolating
    # across the seven noncoincident faces inside the graded region.
    r = data["r"]
    result = {key:[] for key in ("m","u","rho","T","x_chem_2","E_1")}
    for l,h in zip(faces,faces[1:]):
        vol = [shell_volume(r[j],r[j+1]) for j in range(l,h)]
        mass = [v*d for v,d in zip(vol,data["rho"][l:h],strict=True)]
        total = math.fsum(mass)
        for j,dm in enumerate(mass,l):
            expected = data["m"][j+1]-data["m"][j]
            if dm<=0 or not math.isclose(dm,expected,rel_tol=1e-9):
                raise ValueError(f"enclosed mass mismatch at shell {j+1}")
        for key in ("m","u"):
            result[key].append(data[key][h])
        result["rho"].append(total/math.fsum(vol))
        for key in ("T","x_chem_2","E_1"):
            w = vol if key=="E_1" else mass
            values = data[key][l:h]
            result[key].append(values[0] if len(w)==1 else
                               math.fsum(v*x for v,x in zip(w,values,strict=True))/math.fsum(w))
    return result


def compare(a,b):
    if len(a["r"])!=210 or len(b["r"])!=210 or a["r"][0]!=0:
        raise ValueError("expected 209 shells from the origin")
    faces = [i for i,(r,s) in enumerate(zip(a["r"],b["r"])) if r==s]
    if faces != [*range(141),*range(148,210)]:
        raise ValueError("unexpected changed faces")
    for state,weights in [(a,[1]*4+[4]*4),(b,[1+3*(i+.5)/8 for i in range(8)])]:
        r = state["r"]
        unit = math.log(r[148]/r[140])/20
        for j,w in enumerate(weights,140):
            if not math.isclose(math.log(r[j+1]/r[j]),unit*w,rel_tol=1e-12):
                raise ValueError("wrong log width")
    x,y = project(a,faces), project(b,faces)
    for key in x:
        delta = [(t-s) if key in ("u","x_chem_2") else (t-s)/s
                 for s,t in zip(x[key],y[key],strict=True)]
        i = max(range(len(delta)),key=lambda j:abs(delta[j]))
        yield key,faces[i]+1,faces[i+1],delta[i],delta[140]


def run(base,trial,steps):
    check_inputs(base,trial)
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("base_step trial_step time_s time_lo_s field first_shell last_shell worst_delta band_delta".split())
    for i,j in steps:
        cfg,t,a = pilot(base,i)
        other,clock,b = pilot(trial,j)
        if cfg!=other or t!=clock:
            raise ValueError("different configuration or time")
        verify_export(base,i,t,a)
        verify_export(trial,j,t,b)
        for row in compare(a,b):
            writer.writerow([i,j,*t,*row])


if __name__=="__main__":
    base,trial,*steps = sys.argv[1:]
    if len(steps) not in (0,2):
        raise SystemExit("grade.py BASE TRIAL [BASE_STEP TRIAL_STEP]")
    run(Path(base),Path(trial),[tuple(map(int,steps))] if steps else [(i,i) for i in range(3)])
