"""Compare chemistry histories and evaluate floor-free flux diagnostics.

python3 -B test/check_branch_capacity.py CAPACITY CHECKED_FACES NEW_OUT
"""
import math
from pathlib import Path
import sys

from check_radiation_trace import rows, save

COUNTS = (1,2,4,8,16)


def table(path):
    for r in rows(path):
        yield {k:v if k=="forcing" else int(v) if k in ("step","zone","face","n") else float(v)
               for k,v in r.items()}


def diagnostic(f,a,b):
    # Keep the recorded gas background and radiation groups fixed.
    # Keep only the archived flux balance and the harmonic rho T average.
    rho = (f["inner_rho"]+f["outer_rho"])/2
    p = (f["inner_pressure"]+f["outer_pressure"])/2
    hp = 1/(rho*f["gravity"]/p+1/f["r"])
    speed = f["speed"]
    dv = math.log(f["outer_rho"]/f["inner_rho"])
    dp = math.log(f["outer_pressure"]/f["inner_pressure"])
    def drive(gamma):
        return (dv-dp/gamma)/(f["dr"]/hp)
    # Reintegrating the halo and averaging h_p independently should
    # recover the archived velocity scale and buoyancy factor.
    a0 = 1.5*math.sqrt(f["gravity"]*hp/8)
    gamma = (f["inner_mapped"]+f["outer_mapped"])/2
    assert math.isclose(a0,f["a"],rel_tol=1e-12)
    assert math.isclose(drive(gamma),f["drive"],rel_tol=1e-12,abs_tol=1e-14)
    if min(a["gamma"],b["gamma"],a["cp"],b["cp"],a["delta"],b["delta"])<=0:
        return None
    cp = (a["cp"]+b["cp"])/2
    q = (a["cp"]/a["delta"]+b["cp"]/b["delta"])/2
    drag = 2*f["U"]*f["a"]*f["cp_rad"]/cp
    d = drive((a["gamma"]+b["gamma"])/2)
    if speed<=0:
        return 0.
    return 0.75*rho*f["Tf"]*q*speed*d/(1+drag/speed)


def check_history(cap):
    periodic = {(r["step"],r["zone"]):r for r in table(cap/"periodic.csv")}
    finite = {(r["step"],r["zone"],r["n"],r["forcing"]):r for r in table(cap/"forcing.csv")}
    compare = []
    assert len(finite)==2*len(COUNTS)*sum(bool(p["elapsed_s"]) for p in periodic.values())
    for (s,j),p in periodic.items():
        if not p["elapsed_s"]:
            continue
        for forcing in ("constant","ramp"):
            levels = [finite[s,j,n,forcing] for n in COUNTS]
            c = levels[-1]
            parts = [p["frozen"]]+[c[k] for k in ("hp","h2","hep","hepp","dp","hd")]
            assert abs(c["cp"]-math.fsum(parts)) <= 8*math.ulp(sum(map(abs,parts)))
            row = dict(step=s,zone=j,forcing=forcing)
            for key,base in (("cp","frozen"),("gamma","gamma0"),("delta","delta0")):
                scale = max(abs(c[key]),abs(p[base]))
                row[key] = c[key]
                for a,b in zip(levels,levels[1:]):
                    row[key+"_to"+str(b["n"])] = abs(b[key]-a[key])/scale
            compare.append(row)
    return periodic,finite,compare


def check(cap,faces,out):
    periodic,finite,compare=check_history(cap)
    fluxes=[]
    for f in table(faces/"selected.csv"):
        s,j = f["step"],f["face"]
        if (s,j) not in periodic or (s,j+1) not in periodic or not periodic[s,j]["elapsed_s"]:
            continue
        for offset,side in enumerate(("inner","outer")):
            p = periodic[s,j+offset]
            assert p["periodic"]==f[side+"_cp"] and p["gamma"]==f[side+"_law"]
        def fixed(i):
            p = periodic[s,i]
            return dict(cp=p["frozen"],gamma=p["gamma0"],delta=p["delta0"])
        row = {k:f[k] for k in ("step","face","jump","native","balance","branch","evolved")}
        row["frozen"] = diagnostic(f,fixed(j),fixed(j+1))
        for forcing in ("constant","ramp"):
            for n in COUNTS:
                row[forcing+str(n)] = diagnostic(f,finite[s,j,n,forcing],finite[s,j+1,n,forcing])
        fluxes.append(row)
    assert compare and fluxes
    out.mkdir()
    save(out/"comparison.csv",compare)
    save(out/"fluxes.csv",fluxes)
    save(out/"accuracy.csv",[dict(n=n,**{
        k:max(r[k+"_to"+str(n)] for r in compare) for k in ("cp","gamma","delta")
    }) for n in COUNTS[1:]])


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
