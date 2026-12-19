"""Explain the H2 abundance change in each observed interior shell.

Sources and fluxes transport shell mass times x_H2. Remove the mass
change due to bulk flow before attributing an abundance change to
advection. Keep the nonlinear residual, mass error and the difference
between stored stage variables and native abundances visible.
"""
from hashlib import sha256
from itertools import islice
import math
from pathlib import Path
import sys
from check_stream_lw_stage import native, rows, save
from check_lw_rows import B
from cloud_retry_cost import GAMMA, C2


def stage(records, parts, k, theta, dt, digest, nz):
    data = list(islice(records,nz-1))
    assert len(data)==nz-1
    for j,r in enumerate(data,1):
        assert r["observer_digest"]==digest
        assert (int(r["parts"]),int(r["step"]),int(r["k"]))==(parts,k,j)
        assert (float(r["theta"]),float(r["dt"]))==(theta,dt)
        for key in r.keys()-{"observer_digest"}:
            r[key]=float(r[key])
            assert math.isfinite(r[key])
        assert r["mass"]>0 and r["previous_mass"]>0
        storage=(r["mass"]*r["fraction"]-r["previous_mass"]*r["previous_fraction"])/dt
        assert storage-r["advection"]-r["mixing"]-r["chemistry"]==r["residual"]
    return data


def history(a,b):
    # Check the BDF pseudo-state in the same operation order as StageHistory.
    m,m0 = a["mass"],a["previous_mass"]
    q,q0 = m*a["fraction"],m0*a["previous_fraction"]
    extrapolated = m+B*(m-m0)
    assert b["previous_mass"]==extrapolated
    assert b["previous_fraction"]==(q+B*(q-q0))/extrapolated


def stage_weights(a,b):
    # TR product rule: d(mx) - xbar dm = mbar dx.
    # BDF history: ms (x1-x0) = (1+B) mg (xg-x0) + RHS - x1 dm.
    m0,mg,ms=a["previous_mass"],a["mass"],b["previous_mass"]
    factor=(1+B)*mg/(ms*((m0+mg)/2))
    return factor, factor*a["dt"], b["dt"]/ms


def contribution(a,b,x0,x1):
    # Subtract the mass equation at the SAME abundance as the flux
    # reconstruction. A changing, spatially uniform abundance then has
    # exactly zero advective source even when the cell gains mass.
    assert a["previous_fraction"]==x0
    ms=b["previous_mass"]
    xtr=(x0+a["fraction"])/2
    factor,wa,wb=stage_weights(a,b)
    def total(name):
        return math.fsum((wa*a[name],wb*b[name]))
    chemical=total("chemistry")
    advective=math.fsum((wa*(a["advection"]-xtr*a["inflow"]),
                         wb*(b["advection"]-x1*b["inflow"])))
    mixing=total("mixing")
    residual=total("residual")
    def imbalance(r):
        return math.fsum((r["dt"]*r["inflow"],r["previous_mass"],-r["mass"]))
    mass_term=math.fsum((factor*xtr*imbalance(a),x1*imbalance(b)/ms))
    change=x1-x0
    remainder=math.fsum((change,-chemical,-advective,-mixing,-residual,-mass_term))
    return dict(change=change,chemical=chemical,advective=advective,mixing=mixing,
                residual=residual,mass_term=mass_term,remainder=remainder)


def audit(reference,trial,start):
    digest=sha256((Path(__file__).resolve().parents[1]/"scripts/partition_turnover.jl").read_bytes()).hexdigest()
    config,_,initial=native(reference,start-1)
    _,goal,_=native(reference,start)
    records=iter(rows(trial/"h2-stages.csv"))
    proof=rows(trial/"audit/centres.csv")
    results=[]
    for n in (1,2,4):
        path=trial/f"split{n}"
        steps=rows(path/"steps.csv")
        assert len(steps)==n
        old=initial["x_chem_2"]
        for k,r in enumerate(steps,start):
            assert int(r["step"])==k
            cfg,clock,state=native(path,k)
            assert cfg==config and state["r"]==initial["r"]
            assert clock==(float(r["time"]),float(r["time_lo"]))
            checked,=(p for p in proof if p["mode"]==f"split{n}" and int(p["step"])==k)
            new=state["x_chem_2"]
            assert float(checked["xH2"])==new[0]
            dt=float(r["dt"])
            a=stage(records,n,k,0.5,GAMMA*dt,digest,len(state["rho"]))
            b=stage(records,n,k,1.,C2*dt,digest,len(state["rho"]))
            for j,(tr,bdf,x0,x1) in enumerate(zip(a,b,old[:-1],new[:-1],strict=True),1):
                history(tr,bdf)
                assert bdf["fraction"]==x1
                result=contribution(tr,bdf,x0,x1)
                results.append(dict(parts=n,step=k,shell=j,r_cm=state["r"][j],
                                    time=clock[0],time_lo=clock[1],dt=dt,
                                    before=x0,intermediate=tr["fraction"],after=x1,
                                    end_rate_s=bdf["chemistry"]/bdf["mass"],**result))
            old=new
        assert clock==goal
    assert next(records,None) is None
    return results


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Enable assertions and supply REFERENCE TRIAL STEP CSV")
    save(Path(sys.argv[4]),audit(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])))
