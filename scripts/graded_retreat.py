"""Locate the timestep peak and separate advection from compression at fixed radii."""
from math import fsum, isclose, sqrt
from pathlib import Path
import sys

from cloud_prefix import file_digest, valid_advance
from collapse_clock import curvature
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_config, read, shell_volume
from graded_compression import rates
from graded_crossing import write
from graded_force_rate import flux
from graded_timestep import read as table

WINDOWS = ((106,1,583,618),(107,2,586,620),(108,4,587,624))
TARGETS = (9000,12000,15000,18000,20000,22000)


def bdf_density_residual(e,rate):
    """Endpoint density residual divided by endpoint density, using saved stage data."""
    if e["family"]!="rho":
        return ""
    g = 2-sqrt(2)
    b = (1-g)**2/(g*(2-g))
    c = (1-g)/(2-g)
    start,mid,end,dt = (float(e[key]) for key in ("before","mid","after","dt_s"))
    return fsum((end-mid,-b*(mid-start),-c*dt*end*rate))/end


def budget(z,lo,hi):
    """Zero-based bounding faces. Each rate is a signed fraction per second."""
    r,u,q = z["r"],z["u"],z["rho"]
    if not 0<lo<hi<len(q):
        raise ValueError("Expected an internal fixed volume")
    div,_ = rates(r,u)
    masses = [q[k]*shell_volume(r[k],r[k+1]) for k in range(lo,hi)]
    mass = fsum(masses)
    compression = fsum(m*div[k] for k,m in enumerate(masses,lo))/mass
    inner,outer = (flux(r,u,q,k) for k in (lo,hi))
    rate = (inner-outer)/mass
    return dict(mass=mass,compression=compression,advection=rate-compression,rate=rate,
                inner=inner,outer=outer)


def track(root,run,n,first,last):
    def window(name):
        return [s for s in table(root/name) if first<int(s["step"])<=last]
    errors = [e for e in window("step_errors.csv") if e["accepted"]=="true"]
    def state(i):
        p = root/"ck"/f"ck_{i:09d}.h5"
        sha = file_digest(p)
        cfg,t,z = read(p,precise=True,include_h2=False)
        if checkpoint_config(cfg)["mesh"]["mode"]!="eulerian" or len(z["T"])!=65+36*n or file_digest(p)!=sha:
            raise ValueError("Changed checkpoint")
        return t,z,sha
    previous,a,start = state(first)
    elapsed = []
    for i,s,e in zip(range(first+1,last+1),window("solver.csv"),errors,strict=True):
        t,b,sha = state(i)
        dt = float(s["dt_s"])
        if (i!=int(s["step"]) or s["step"]!=e["step"] or dt!=float(e["dt_s"])
                or s["mode"]!="trbdf2" or t!=(float(s["time_s"]),float(s["time_lo_s"]))
                or not valid_advance(previous,t,dt) or a["r"]!=b["r"] or b["T"][0]<=a["T"][0]):
            raise ValueError("Invalid trajectory segment")
        k = int(e["k"])
        name = "x_chem_"+e["component"] if e["family"]=="x" else e["family"]
        if (float(e["before"])!=a[name][k-1] or float(e["after"])!=b[name][k-1]
                or not isclose(curvature(e),float(s["error_estimate"]),rel_tol=1e-10)):
            raise ValueError(f"Error peak mismatch {run} {i}")
        elapsed.append(dt)
        common = budget(b,15*n,16*n)
        local = budget(b,k-1,k)
        old = budget(a,k-1,k)
        measured = (local["mass"]-old["mass"])/dt
        estimate = fsum((local["inner"],old["inner"],-local["outer"],-old["outer"]))/2
        norm = fsum(abs(v[side]) for v in (old,local) for side in ("inner","outer"))/2
        yield dict(run=run,step=i,sha=sha,start=start,time=t[0],time_lo=t[1],dt=dt,elapsed=fsum(elapsed),
                   initial=a["T"][0],central=b["T"][0],family=name,k=k,weight=float(e["weight"]),
                   error=float(s["error_estimate"]),left=b["r"][k-1]/R_SUN,right=b["r"][k]/R_SUN,
                   rho=b["rho"][k-1],T=b["T"][k-1],x=b["x_chem_2"][k-1],
                   change=(b["rho"][k-1]-a["rho"][k-1])/a["rho"][k-1],
                   old_compression=old["compression"],old_advection=old["advection"],
                   mid_rho=e["mid"] if name=="rho" else "",
                   defect=(measured-estimate)/norm,bdf=bdf_density_residual(e,local["rate"]),**local,
                   fixed_left=b["r"][15*n]/R_SUN,fixed_right=b["r"][16*n]/R_SUN,
                   **{"fixed_"+key:v for key,v in common.items()})
        previous,a,start = t,b,sha


def matched(rows):
    for target in TARGETS:
        i, = (i for i,r in enumerate(rows) if r["initial"]<target<=r["central"])
        a,b = rows[max(0,i-1)],rows[i]
        f = (target-b["initial"])/(b["central"]-b["initial"])
        elapsed = b["elapsed"]-(1-f)*b["dt"]
        if target==TARGETS[0]:
            zero = elapsed
            continue
        if i==0:
            raise ValueError("Missing bracket")
        def interp(key):
            return a[key]+f*(b[key]-a[key])
        yield dict(run=b["run"],target=target,step=b["step"],fraction=f,elapsed=elapsed-zero,
                   **{key:interp("fixed_"+key) for key in ("mass","rate","compression","advection")})


if __name__=="__main__":
    roots = list(map(Path,sys.argv[1:4]))
    out = Path(sys.argv[4])
    blocks = [list(track(root,*w)) for root,w in zip(roots,WINDOWS,strict=True)]
    rows = [r for block in blocks for r in block]
    if len({(r["fixed_left"],r["fixed_right"]) for r in rows})!=1:
        raise ValueError("Different radii")
    comparison = [r for block in blocks for r in matched(block)]
    out.mkdir()
    write(out/"history.csv",rows)
    write(out/"matched.csv",comparison)
