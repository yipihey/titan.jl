"""Mass loading at nested radii while central density crosses the surface fallback."""
from math import fsum, log, pi, sqrt
from pathlib import Path
import sys

from cloud_prefix import file_digest, valid_advance
from compare_cloud_forces import R_SUN
from compare_cloud_states import read, checkpoint_config
from force_window import G
from graded_crossing import write
from graded_force_rate import flux
from graded_timestep import read as table

M_SUN = 1.98847e33
YEAR = 3.15576e7
FACES = range(1,25)


def snapshots(root,run,n):
    history = {int(float(r["step"])):r for r in table(root/"diagnostics.csv")}
    grid = None
    durations = []
    for i in range(620,635):
        path = root/"ck"/f"ck_{i:09d}.h5"
        digest = file_digest(path)
        cfg,t,z = read(path,precise=True,include_h2=False)
        d = history[i]
        dt = float(d["dt_s"])
        if (t!=(float(d["time_s"]),float(d["time_lo_s"])) or
            len(z["rho"])!=65+36*n or checkpoint_config(cfg)["mesh"]["mode"]!="eulerian"
            or file_digest(path)!=digest or z["T"][0]!=float(d["T_c"])):
            raise ValueError("Changed state")
        if grid is not None:
            if z["r"]!=grid or not valid_advance(previous,t,dt):
                raise ValueError("Invalid time or mesh")
            durations.append(dt)
        j = int(float(d["j_surface"]))-1
        if not 0<=j<len(z["m"]) or z["m"][j]/M_SUN!=float(d["M_surface"]) or z["r"][j]/R_SUN!=float(d["R_surface"]):
            raise ValueError("Marker mismatch")
        flow,shift = split(old,z["m"],last,j) if grid is not None and last and j else (None,None)
        grid,previous,old,last = z["r"],t,z["m"],j
        state = dict(run=run,step=i,sha=digest,elapsed=fsum(durations),rho=z["rho"][0],
                     surface=j,surface_radius=grid[j]/R_SUN,surface_mass=float(d["M_surface"]),
                     shock=float(d["R_accretion_shock"]),flow=flow,shift=shift)
        profile = []
        for face in FACES:
            k = face*n
            profile.append(dict(run=run,step=i,face=face,radius=grid[k]/R_SUN,
                                mass=z["m"][k]/M_SUN,inward=-flux(grid,z["u"],z["rho"],k)*YEAR/M_SUN))
        yield state,profile


def split(old,new,i,j):
    """Match the explorer's convention of holding the larger radius fixed."""
    k = max(i,j)
    return (new[k]-old[k])/M_SUN,fsum((new[j]-new[k],old[k]-old[i]))/M_SUN


def crossing(rows,target,logarithmic,fields=("elapsed","mass","inward")):
    if any(a["rho"]>=b["rho"] or a["elapsed"]>=b["elapsed"] or a["radius"]!=b["radius"]
           for a,b in zip(rows,rows[1:])):
        raise ValueError("Expected fixed face and increasing central density and time")
    (a,b), = [(a,b) for a,b in zip(rows,rows[1:]) if a["rho"]<target<=b["rho"]]
    ratio = log if logarithmic else float
    f = (ratio(target)-ratio(a["rho"]))/(ratio(b["rho"])-ratio(a["rho"]))
    return {k:a[k]+f*(b[k]-a[k]) for k in fields}


def time_mean(knots,key):
    integral = fsum((x[key]+y[key])*(y["elapsed"]-x["elapsed"])/2
                    for x,y in zip(knots,knots[1:]))
    return integral/(knots[-1]["elapsed"]-knots[0]["elapsed"])


def measure(rows,lo=0.010,hi=0.013):
    """Time-averaged inflow and independent quadrature of the instantaneous flux."""
    if not 0<lo<hi:
        raise ValueError("Invalid central density bracket")
    def estimate(logarithmic):
        a,b = [crossing(rows,x,logarithmic) for x in (lo,hi)]
        dt = b["elapsed"]-a["elapsed"]
        mid = [r for r in rows if lo<r["rho"]<hi]
        knots = [a,*mid,b]
        return dict(dt=dt,start=a["mass"],end=b["mass"],mean=(b["mass"]-a["mass"])*YEAR/dt,
                    trapezoid=time_mean(knots,"inward"),growth_ff=log(b["mass"]/a["mass"])*sqrt(3*pi/(32*G*hi))/dt)
    trial = estimate(False)
    return dict(run=rows[0]["run"],face=rows[0]["face"],radius=rows[0]["radius"],
                **estimate(True),linear_dt=trial["dt"],linear_mean=trial["mean"])


def main(roots,out):
    states,samples,results = [],[],[]
    for run,n,root in zip((106,107,108),(1,2,4),roots,strict=True):
        data = []
        for state,profile in snapshots(root,run,n):
            states.append(state)
            samples.extend(profile)
            data.extend(state|row for row in profile)
        for face in FACES:
            r = measure([s for s in data if s["face"]==face])
            if run!=106 and results[face-1]["radius"]!=r["radius"]:
                raise ValueError("Unmatched physical radii")
            results.append(r)
    out.mkdir()
    write(out/"states.csv",states)
    write(out/"samples.csv",samples)
    write(out/"rates.csv",results)


if __name__=="__main__":
    main(list(map(Path,sys.argv[1:4])),Path(sys.argv[4]))
