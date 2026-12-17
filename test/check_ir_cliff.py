"""Resolve the IR time estimator into direction and annulus contributions.

Each term uses the secant of log(E+floor) from the same pair of scalar
states. This is additive without linearizing the time estimator. All
terms here are before the controller's local weighting.
"""
from decimal import localcontext
import math
from pathlib import Path
import subprocess
import sys

from cloud_ray_balance import balance, history, ray_grid
from cloud_retry_cost import GAMMA
from compare_cloud_states import read
from compare_projection_window import records, save


def energies(path, cfg, r, bath, grid):
    c, _, s = read(path, precise=True)
    assert c == cfg and r == s["r"]
    col = history(path, len(grid))
    check = balance(bath, grid, col, s["E_1"], s["ir_lo"])
    return s, col, check


def resolve(states, shell, rays, rtol):
    k = shell-1
    final = states[2][0]
    floor = .05*sum(final[f"E_{g}"][k] for g in range(1,7))
    e = [s["E_1"][k] for s,_,_ in states]
    def slope(a,b):
        return math.log1p((b-a)/(a+floor))/(b-a) if a!=b else 1/(a+floor)
    # TR-BDF2 time estimator in Titan. The time-independent CMB cancels.
    factor = (1-GAMMA)/(3*rtol)
    left = factor*slope(*e[:2])/GAMMA
    right = factor*slope(*e[1:])/(1-GAMMA)
    scalar = (e[2]-e[1])*right-(e[1]-e[0])*left
    terms = []
    for j,(i,w) in enumerate(rays,1):
        for d,name in enumerate(("in","out")):
            a,b,c = [col[d][i]+col[d+2][i] for _,col,_ in states]
            value = float(w*(c-b))*right-float(w*(b-a))*left
            terms.append(dict(annulus=j,direction=name,term=value))
    inward,outward = (math.fsum(r["term"] for r in terms if r["direction"]==d)
                      for d in ("in","out"))
    # Allow for the measured mismatch between angular and scalar means
    # at each stage plus summation roundoff.
    gaps = [abs(check["relative_gap"])*x for x,(_,_,check) in zip(e,states,strict=True)]
    bound = (gaps[2]+gaps[1])*right+(gaps[1]+gaps[0])*left
    rounding = 32*sys.float_info.epsilon*max(e)*(left+right)
    assert abs(inward+outward-scalar)<=bound+rounding
    peak = max(terms,key=lambda row:abs(row["term"]))
    return dict(shell=shell,raw=scalar,inward=inward,outward=outward,
                discrepancy=inward+outward-scalar,peak=peak["annulus"],beam=peak["direction"],
                contribution=peak["term"],tr_flux=states[1][0]["F_1"][31],
                end_flux=final["F_1"][31],dT_K=final["T"][k]-states[0][0]["T"][k]),terms


def check(root, folder, initial, out):
    cfg, _, s = read(root/"ck/ck_000000673.h5",precise=True)
    r = s["r"]
    c,radii,bath,grid = ray_grid(initial)
    assert c==cfg and radii==r
    original = folder/"original"
    subprocess.run(["h5diff","-q",root/"ck/ck_000000674.h5",original/"accepted.h5"],check=True)
    summary, components, angular = [], [], []
    for mode in ("original","recovery","shape","both"):
        path = folder/mode
        work, = records(path/"work.csv")
        assert work["mode"]==mode
        errors = list(records(path/"errors.csv"))
        n = int(work["estimates"])
        assert {int(x["attempt"]) for x in errors}==set(range(1,n+1))
        def stage(file, i, label):
            data = energies(file,cfg,r,bath,grid)
            angular.append(dict(mode=mode,attempt=i,stage=label,**data[2]))
            return data
        start = stage(root/"ck/ck_000000673.h5",0,"start")
        for i in range(1,n+1):
            rows = [x for x in errors if int(x["attempt"])==i]
            winner = max(rows,key=lambda x:float(x["value"]))
            assert float(winner["value"])==float(winner["emax"])
            assert (float(winner["value"])<=float(winner["limit"]))==(i==n)
            if i==n:
                assert work["dt"]==winner["dt"] and work["error"]==winner["emax"]
            meta = dict(mode=mode,attempt=i,dt_s=float(winner["dt"]),accepted=int(i==n),
                        family=winner["family"],component=winner["component"],
                        zone=winner["k"],error=float(winner["value"]))
            states = [start,stage(path/f"mid-{i}.h5",i,"tr"),stage(path/f"end-{i}.h5",i,"end")]
            for shell in (31,32):
                values,terms = resolve(states,shell,grid[shell-1],float(winner["rtol"]))
                if (winner["family"],winner["component"],int(winner["k"]))==("E","1",shell):
                    # Independent log1p vs solver differences of logarithms.
                    assert math.isclose(abs(values["raw"])*float(winner["weight"]),
                                        meta["error"],abs_tol=1e-11)
                summary.append(dict(**meta,**values))
                components.extend(dict(mode=mode,attempt=i,shell=shell,**t) for t in terms)
    out.mkdir()
    for name,data in (("response",summary),("rays",components),("angles",angular)):
        save(out/f"{name}.csv",data)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise ValueError("Expected RUN TRIALS INITIAL_CHECKPOINT NEW_OUTPUT with assertions")
    root, folder, initial, out = map(Path,sys.argv[1:])
    with localcontext() as context:
        context.prec = 80
        check(root,folder,initial,out)
