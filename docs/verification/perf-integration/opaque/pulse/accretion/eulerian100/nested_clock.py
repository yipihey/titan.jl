"""Bracket a 233-zone snapshot in the 209-zone clock and compare common shells."""
import csv
import math
from pathlib import Path
import sys

from compare import rows
from gravity import G
from profiles import checkpoint


def history(root):
    track = [(0.,0.)]
    for i,row in enumerate(rows(root/"solver.csv"),1):
        clock = float(row["time_s"]),float(row["time_lo_s"])
        dt = float(row["dt_s"])
        if int(row["step"])!=i or dt<=0 or not math.isclose(elapsed(clock,track[-1]),dt,rel_tol=1e-12):
            raise ValueError("invalid accepted clock")
        track.append(clock)
    return track


def elapsed(a,b):
    return math.fsum((a[0]-b[0],a[1]-b[1]))


def bracket(track,t):
    for j,clock in enumerate(track):
        offset = elapsed(clock,t)
        if offset==0:
            return j,j,0.
        if offset>0:
            if j==0:
                break
            return j-1,j,elapsed(t,track[j-1])/elapsed(clock,track[j-1])
    raise ValueError("outside saved time range")


def common(root,step,nz):
    _,(r,u,rho,temp,x)=checkpoint(root,step,nz,("r","u","rho","T","x_chem"))
    if nz not in (209,233) or len(x)!=6*nz or len(r)!=nz+1 or r[0]!=0:
        raise ValueError("unexpected grid or chemistry layout")
    faces = list(range(210))
    if nz==233:
        # One-based parent shells 117–140 have two daughters each.
        faces = [i+min(24,max(0,i-116)) for i in faces]
    out = []
    for a,b in zip(faces,faces[1:]):
        def volume(j):
            return (r[j+1]-r[j])*(r[j+1]**2+r[j+1]*r[j]+r[j]**2)
        weights = [volume(i)*rho[i] for i in range(a,b)]
        mass = math.fsum(weights)
        if not all(w>0 and math.isfinite(w) for w in weights):
            raise ValueError("invalid shell mass")
        def mean(values):
            return math.fsum(w*v for w,v in zip(weights,values,strict=True))/mass
        out.append((r[b], u[b], mass/math.fsum(volume(i) for i in range(a,b)),
                    mean(temp[a:b]),mean(x[6*a+1:6*b:6]),mean(x[6*a+5:6*b:6])))
    return out


def compare(left,right,fine,f):
    diffs = []
    for i,(a,b,c) in enumerate(zip(left,right,fine,strict=True),1):
        if a[0]!=b[0] or b[0]!=c[0]:
            raise ValueError("different shell boundaries")
        values = []
        for j in range(1,len(a)):
            reference = a[j]+f*(b[j]-a[j])
            scale = reference if j in (2,3) else 1.
            d,span = (c[j]-reference)/scale,abs(b[j]-a[j])/scale
            if not math.isfinite(d+span):
                raise ValueError("invalid profile")
            values.append((d,span))
        diffs.append((i,values))
    for region,part in (("inner",diffs[:116]),("split",diffs[116:140]),("outer",diffs[140:])):
        for j,name in enumerate(("u_cm_s","rho_rel","T_rel","xH2_absunits","xHD_absunits")):
            zone,values = max(part,key=lambda row:abs(row[1][j][0]))
            yield region,name,zone,*values[j]


def first_split(base,trial):
    """Check the first unequal duration against the unrestricted PI branch."""
    a,b = [list(rows(p/"solver.csv")) for p in (base,trial)]
    i = next(j for j,(u,v) in enumerate(zip(a,b)) if float(u["dt_s"])!=float(v["dt_s"]))
    if i<2:
        raise ValueError("insufficient controller history")
    def prediction(track):
        prev,current,after = track[i-2:i+1]
        if current["next_limiter"]!="controller" or any(
                int(r[k]) for r in (current,after) for k in ("rejected_newton","rejected_error")):
            raise ValueError("not an unrestricted PI step")
        growth = .9*float(current["error_estimate"])**(-.55)*float(prev["error_estimate"])**.2
        dt = growth*float(current["dt_s"])
        if not (.5<growth<1.5 and math.isclose(dt,float(after["dt_s"]),rel_tol=1e-14)):
            raise ValueError("controller prediction mismatch")
        return dt
    for root in (base,trial):
        checks = [r for r in rows(root/"step_errors.csv") if int(r["step"])==i]
        if len(checks)!=1 or (checks[0]["family"],checks[0]["component"])!=("x","6"):
            raise ValueError("first difference was not preceded by an HD estimate")
    return i+1,prediction(a),prediction(b)


def report(base,trial,steps):
    a,b = history(base),history(trial)
    rho0 = common(base,0,209)[0][2]
    tff = math.sqrt(3*math.pi/(32*G*rho0))
    for i in steps:
        l,h,f = bracket(a,b[i])
        left = common(base,l,209)
        right = left if h==l else common(base,h,209)
        fine = common(trial,i,233)
        for row in compare(left,right,fine,f):
            yield i,l,h,f,elapsed(b[i],a[0])/tff,elapsed(a[h],a[l])/tff,*row


if __name__=="__main__":
    if sys.argv[3:]==["--split"]:
        step,a,b = first_split(Path(sys.argv[1]),Path(sys.argv[2]))
        print(f"step {step}, reference {a} s, trial {b} s, difference {b-a} s")
        sys.exit()
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("trial left right fraction age_tff bracket_tff region quantity zone delta span".split())
    for row in report(Path(sys.argv[1]),Path(sys.argv[2]),map(int,sys.argv[3:])):
        writer.writerow([v if isinstance(v,str) else f"{v:.12g}" for v in row])
