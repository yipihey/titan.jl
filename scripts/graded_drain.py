"""Compare a common shell after its mass peak and isolate face reconstruction effects."""
from math import fsum,isclose
from pathlib import Path
import sys

from cloud_prefix import valid_advance, file_digest
from compare_cloud_states import read, shell_volume
from graded_crossing import write
from graded_retreat import budget,table

# Each interval brackets the fixed shell's first flux reversal during the retreat.
CASES = ((106,1,616,625),(107,2,613,621),(108,4,615,626))


def restrict(z,n,m,parents=19):
    """Rebin a fine snapshot onto a nested mesh with m subcells per parent."""
    if n<=0 or m<=0 or n%m or parents<=0 or parents*n>len(z["rho"]):
        raise ValueError("Non-nested mesh")
    # Only need the inner mesh, including two donor neighbours on both sides.
    r,u,q = z["r"],z["u"],z["rho"]
    stride = n//m
    indices = range(0,parents*n+1,stride)
    radii = [r[i] for i in indices]
    density = [fsum(q[j]*shell_volume(r[j],r[j+1]) for j in range(i,i+stride))/
               shell_volume(r[i],r[i+stride]) for i in indices[:-1]]
    return dict(r=radii,u=[u[i] for i in indices],rho=density)


def snapshots(root,run,n,first,last):
    solver = {int(r["step"]):r for r in table(root/"solver.csv")}
    grid = None
    durations = []
    rows = []
    for step in range(first,last+1):
        path = root/"ck"/f"ck_{step:09d}.h5"
        sha = file_digest(path)
        _,stamp,z = read(path,precise=True,include_h2=False)
        s = solver[step]
        dt = float(s["dt_s"])
        if (stamp!=(float(s["time_s"]),float(s["time_lo_s"])) or sha!=file_digest(path)
                or len(z["T"])!=65+36*n):
            raise ValueError("Inconsistent checkpoint")
        if grid is not None:
            if z["r"]!=grid or not valid_advance(prev,stamp,dt):
                raise ValueError("Inconsistent mesh or time")
            durations.append(dt)
        prev,grid = stamp,z["r"]
        b = budget(z,15*n,16*n)
        row = dict(run=run,step=step,sha=sha,elapsed=fsum(durations),T=z["T"][0],
                   inner=b["inner"],outer=b["outer"],mass=b["mass"],rate=b["rate"])
        for m in (1,2):
            if n>=m:
                c = budget(restrict(z,n,m),15*m,16*m)
                if not isclose(b["mass"],c["mass"],rel_tol=1e-14):
                    raise ValueError("Lost mass on restriction")
                row[f"rate{m}"] = c["rate"]
            else:
                row[f"rate{m}"] = None
        rows.append(row)
    return grid[:19*n+1:n],rows


def interpolate(a,b,f,key):
    if not 0<=f<=1:
        raise ValueError("No extrapolation")
    x,y = a[key],b[key]
    return None if x is None else x+f*(y-x)


def align(rows):
    (a,b), = [(a,b) for a,b in zip(rows,rows[1:]) if a["rate"]>=0>b["rate"]]
    zero = interpolate(a,b,a["rate"]/(a["rate"]-b["rate"]),"elapsed")
    for offset in (0,5000,10000,14000):
        t = zero+offset
        (a,b), = [(a,b) for a,b in zip(rows,rows[1:]) if a["elapsed"]<=t<b["elapsed"]]
        f = (t-a["elapsed"])/(b["elapsed"]-a["elapsed"])
        data = {k:interpolate(a,b,f,k) for k in ("T","mass","inner","outer","rate","rate1","rate2")}
        if not offset:
            initial = data["mass"]
        yield dict(run=a["run"],seconds=offset,lower=a["step"],fraction=f,
                   drained=1-data["mass"]/initial,**data)


if __name__=="__main__":
    roots = list(map(Path,sys.argv[1:4]))
    out = Path(sys.argv[4])
    runs = [snapshots(d,*w) for d,w in zip(roots,CASES,strict=True)]
    if not runs[0][0]==runs[1][0]==runs[2][0]:
        raise ValueError("Unmatched original faces")
    rows = [r for _,block in runs for r in align(block)]
    out.mkdir()
    write(out/"snapshots.csv",[r for _,block in runs for r in block])
    write(out/"aligned.csv",rows)
