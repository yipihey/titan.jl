"""Verify mass tracking, moving inventories, face forces and boundary work."""
from bisect import bisect_left
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_ion_thermal import BASE, KB, EPS, indexed, numeric, save
from check_finite_ions import check_conservation
from check_lw_dose import clock, clock_after, mixed_contract, snapshot
from check_scatter_window import digest
from compare_cloud_states import shell_volume
from force_window import G


def track(s,m):
    j = bisect_left(s["m"],m)
    a,b = s["r"][j-1:j+1]
    r = math.cbrt(a**3 + (m-s["m"][j-1])/(4*math.pi/3*s["rho"][j-1]))
    u,v = s["u"][j-1:j+1]
    return r,u+(v-u)*(r-a)/(b-a)


def inputs(series,root,parent):
    boundary = root/"boundary.toml"
    assert digest(boundary) == tomllib.loads((BASE/"contract.toml").read_text())["run"]["boundary.toml"]
    halo = tomllib.loads(boundary.read_text())["ext_halo"]
    _,contract = mixed_contract(200)
    starts = indexed(parent/"energy/start.csv","step","k")
    cells = [numeric(starts["279",str(k)]) for k in (1,2)]
    times = indexed(series/"steps.csv","step")
    snapshots = {}
    for n in range(279,293):
        snap = snapshot(series/f"checkpoint-{n}",contract)
        s = snap.state
        row = times[str(n),]
        dt = float(row["dt"])
        assert clock(row) == (snap.time,snap.time_lo)
        if n == 279:
            r,R = s["r"][1:3]
            assert [q["rho"] for q in cells] == s["rho"][:2]
            masses = s["rho"][0]*shell_volume(0,r),s["rho"][1]*shell_volume(r,R)
            initial = r,s["u"][1],R,cells
        else:
            assert clock_after(last,dt) == clock(row)
        last = clock(row)
        snapshots[n] = dt,track(s,masses[0]),track(s,sum(masses))
    return initial,masses,halo,snapshots


def slopes(mode,snapshots):
    # Independently solve for the spline's second derivatives, using
    # prescribed velocities at the beginning and end of the experiment.
    h,r,v = zip(*((dt,*outer) for dt,_,outer in snapshots.values()))
    if mode != "spline":
        return v
    d = [(r[i]-r[i-1])/h[i] for i in range(1,len(r))]
    rhs = [6*(b-a) for a,b in zip((v[0],*d),(*d,v[-1]))]
    diag = [2*(a+b) for a,b in zip((0,*h[1:]),(*h[1:],0))]
    for i in range(1,len(r)):
        fac = h[i]/diag[i-1]
        diag[i] -= fac*h[i]
        rhs[i] -= fac*rhs[i-1]
    acc = [rhs[-1]/diag[-1]]
    for i in reversed(range(len(r)-1)):
        acc.append((rhs[i]-h[i+1]*acc[-1])/diag[i])
    acc.reverse()
    return [v[0]]+[d[i-1]+h[i]*(acc[i-1]+2*acc[i])/6 for i in range(1,len(r))]


def record(stream,mode,key):
    row = next(stream)
    assert row["mode"] == mode and [int(row[k]) for k in ("N","step","i")] == key
    return numeric(row,("mode",))


def check_cell(q,old,start,mass,volume):
    assert q["rho"] == mass/volume and q["T"] > 0 and q["pressure"] > 0
    assert 0 <= q["defect"] <= 64*EPS and 0 <= q["flux"] <= 128*EPS
    reservoirs = {k:start[k]*(q["rho"]/start["rho"]) for k in ("nH_tot","nD_tot","nHe_tot")}
    check_conservation(q,reservoirs)
    mean = (old["pressure"]+q["pressure"])/2
    change = q["energy"]-old["energy"]
    work = mean*(1/q["rho"]-1/old["rho"])
    thermal = reservoirs["nH_tot"]*KB*old["T"]/q["rho"]
    # The independent difference of reciprocal densities rounds both
    # operands. Include target storage separately from the Newton scale.
    bound = 64*EPS*thermal+math.ulp(q["energy"])+4*EPS*mean*(1/q["rho"]+1/old["rho"])
    assert abs(change+work) <= bound
    return mean,mass*change


def verify(mode,folder,source,levels):
    initial,masses,halo,snaps = source
    mu = sum(masses)/2
    omega2 = (4*math.pi/3)*G*halo["rho_tab"][0]
    slopes_at = slopes(mode,snaps)
    endpoints,summary,prev,turns = [],[],[],[]
    with (folder/"motion.csv").open() as f, (folder/"cells.csv").open() as g:
        motion,cells = csv.DictReader(f),csv.DictReader(g)
        for N in levels:
            r,u,R,old = initial
            points,losses,piston = [],[],[]
            force_error = flux_error = 0.
            for n in range(280,293):
                duration,(ref,speed),(end,_) = snaps[n]
                start = snaps[n-1][2][0]
                crossings = 0
                for i in range(1,N+1):
                    key = [N,n,i]
                    a = record(motion,mode,key)
                    x,v,y = a["r"],a["u"],a["outer"]
                    dt,t = duration/N,i/N
                    boundary = (1-t)*start+t*end
                    if mode != "linear":
                        boundary += t*(1-t)*((2*t-1)*(end-start)+duration*(
                            (1-t)*slopes_at[n-280]-t*slopes_at[n-279]))
                    assert abs(y-boundary) <= 8*math.ulp(y)
                    assert abs(ref-a["ref"]) <= 8*math.ulp(ref)
                    assert abs(speed-a["speed"]) <= 32*EPS*max(abs(speed),abs(a["speed"]),1.)
                    assert dt == a["dt"] and 0 < x < y < halo["r_tab"][0]
                    assert abs(x-r-dt*(u+v)/2) <= math.ulp(r)
                    left,right = [record(cells,mode,key) for _ in range(2)]
                    assert (left["k"],right["k"]) == (1,2)
                    pl,du = check_cell(left,old[0],initial[3][0],masses[0],shell_volume(0,x))
                    pr,dw = check_cell(right,old[1],initial[3][1],masses[1],shell_volume(x,y))
                    area = 4*math.pi/3*(r*r+r*x+x*x)
                    grav = G*masses[0]/(x*r)+omega2*(x+r)/2
                    press = area*(pl-pr)/mu
                    scale = dt*(grav+area*(pl+pr)/mu)+abs(u)+abs(v)
                    error = abs((v-u)-dt*(press-grav))/scale
                    assert error <= 260*EPS and abs(a["defect"]) <= 256*EPS*a["scale"]
                    for exact,k in ((grav,"gravity"),(press,"pressure"),(scale,"scale")):
                        assert math.isclose(exact,a[k],rel_tol=4*EPS)
                    force_error = max(force_error,error)
                    flux_error = max(flux_error,left["flux"],right["flux"])
                    dk = mu*(v-u)*(v+u)/2
                    dg = mu*(x-r)*grav
                    work = pr*(y-R)*(4*math.pi/3)*(y*y+R*y+R*R)
                    losses.append(math.fsum([du,dw,dk,dg,work]))
                    piston.append(work)
                    if u*v < 0:
                        crossings += 1
                        turns.append(dict(mode=mode,N=N,step=n,count=crossings,
                                     direction="out" if v>0 else "in",lower=(i-1)*dt,upper=i*dt,
                                     estimate=(i-1+u/(u-v))*dt))
                    r,u,R,old = x,v,y,[left,right]
                    points.append((x,v,left["T"],press-grav))
                instant = 4*math.pi*r*r*(left["pressure"]-right["pressure"])/mu-G*masses[0]/r**2-omega2*r
                endpoints.append(dict(mode=mode,N=N,step=n,r=r,u=u,outer=R,ref=ref,speed=speed,
                                      T=left["T"],rho=left["rho"],pressure=left["pressure"],
                                      xH2p=2*left["nH2p"]/initial[3][0]["nH_tot"]*initial[3][0]["rho"]/left["rho"],
                                      acceleration=instant,crossings=crossings))
            delta = [""]*3
            if prev:
                delta = [max(abs(p[k]-q[k]) for p,q in zip(prev,points[1::2],strict=True)) for k in range(3)]
            prev = points
            gross = math.fsum(map(abs,piston))
            summary.append(dict(mode=mode,N=N,r=r,u=u,T=left["T"],dr=delta[0],du=delta[1],dT=delta[2],
                           max_accel=max(abs(p[3]) for p in points),flux_error=flux_error,force_error=force_error,
                           work_on=-math.fsum(piston),signed=math.fsum(losses)/gross,
                           absolute=math.fsum(map(abs,losses))/gross))
        assert next(motion,None) is None and next(cells,None) is None
    return summary,endpoints,turns


def audit(series,root,parent,folder,out):
    source = inputs(series,root,parent)
    tables = [verify(m,folder/("shell-"+m),source,[2**i for i in range(11)])
              for m in ("hermite","linear","spline")]
    out.mkdir()
    for i,name in enumerate(("summary","endpoints","turns")):
        save(out/(name+".csv"),[r for table in tables for r in table[i]])


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 6:
        raise SystemExit("Expected SERIES ROOT PARENT FOLDER NEW_OUT")
    audit(*map(Path,sys.argv[1:]))
