"""Compare fresh nested pilots on the 209-zone parent mesh at identical clocks."""
import argparse
import csv
import json
import math
from pathlib import Path
import struct
import sys

from compare_cloud_states import read, shell_volume
from force_window import saved_frames


def pilot(root, step):
    return read(root/"ck"/f"ck_{step:09d}.h5", precise=True)


def verify_export(root, step, clock, data):
    _, t, frame = next(saved_frames(root,step,step))
    if t != clock[0]:
        raise ValueError("wrong frame time")
    r, u = data["r"], data["u"]
    expected = {
        "logr": [math.log10(((a**3+b**3)/2)**(1/3)/6.957e10) for a,b in zip(r,r[1:])],
        "logrho": list(map(math.log10, data["rho"])),
        "logT": list(map(math.log10, data["T"])),
        "xH2": data["x_chem_2"],
        "u": [(a+b)/2e5 for a,b in zip(u,u[1:])],
    }
    for name, values in expected.items():
        for i,(x,y) in enumerate(zip(values,frame[name],strict=True)):
            if struct.pack("<f",x) != struct.pack("<f",y):
                raise ValueError(f"frame {step} {name} mismatch in shell {i+1}")


def compare(a, b):
    faces = [0]
    for r in a["r"][1:]:
        faces.append(b["r"].index(r, faces[-1]+1))
    if a["r"][0] != 0 or b["r"][0] != 0 or faces[-1] != len(b["rho"]):
        raise ValueError("different domains")
    if len(a["rho"]) != 209 or len(b["rho"]) not in (233, 281):
        raise ValueError("wrong grid")
    subdivisions = (len(b["rho"])-209)//24 + 1
    for i, (l, h) in enumerate(zip(faces, faces[1:])):
        if h-l != (subdivisions if 116 <= i < 140 else 1):
            raise ValueError("wrong refined interval")
    def weights(data):
        v = [shell_volume(l,h) for l,h in zip(data["r"],data["r"][1:])]
        m = [x*d for x,d in zip(v,data["rho"],strict=True)]
        for i,w in enumerate(m):
            if w <= 0 or not math.isclose(w,data["m"][i+1]-data["m"][i],rel_tol=1e-9):
                raise ValueError(f"inconsistent mass in shell {i+1}")
        return v,m

    va, _ = weights(a)
    vb, mb = weights(b)
    def average(name, l, h, w):
        if h == l+1:
            return b[name][l]
        return math.fsum(w[i]*b[name][i] for i in range(l,h))/math.fsum(w[l:h])
    for field in ("m","u","rho","T","x_chem_2","E_1"):
        diffs = []
        for i, (l,h) in enumerate(zip(faces,faces[1:])):
            if field in ("m","u"):
                delta = b[field][h]-a[field][i+1]
            elif field == "rho":
                delta = math.fsum(mb[l:h])/va[i]-a[field][i] if h-l>1 else b[field][l]-a[field][i]
            else:
                delta = average(field,l,h,vb if field=="E_1" else mb)-a[field][i]
            if field in ("m","rho","T","E_1"):
                delta /= a[field][i+1 if field=="m" else i]
            diffs.append(delta)
        k = max(range(len(diffs)),key=lambda i:abs(diffs[i]))
        yield field,k+1,diffs[k]


def run(parent, trial, steps):
    def source(root):
        meta = json.loads((root/"provenance.json").read_text())
        return meta["files"],meta["git"],(root/"boundary.toml").read_bytes()
    if source(parent) != source(trial):
        raise ValueError("different source or boundary")
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step,fine_step,time_s,time_lo_s,field,shell,delta".split(","))
    for step, fine_step in steps:
        cfg,t,a = pilot(parent,step)
        other,clock,b = pilot(trial,fine_step)
        if t != clock or cfg != other:
            raise ValueError("mismatched time or configuration")
        verify_export(parent,step,t,a)
        verify_export(trial,fine_step,t,b)
        for row in compare(a,b):
            writer.writerow([step,fine_step,*t,*row])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("trial",type=Path)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--through",type=int,help="compare each saved step starting from zero")
    selection.add_argument("--pair",nargs=2,type=int,help="compare just these two endpoint steps")
    args = parser.parse_args()
    if min(args.pair or [args.through]) < 0:
        parser.error("step must be nonnegative")
    steps = [args.pair] if args.pair else ((i,i) for i in range(args.through+1))
    run(args.parent,args.trial,steps)
