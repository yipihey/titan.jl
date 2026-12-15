"""Audit two-stage central chemistry against trial or managed checkpoints.

The archive mode uses cloud_radiation_trace.jl output, including the
central H₂ and HD residuals seen by Newton in each converged stage.
"""
from decimal import Decimal as D, localcontext
from itertools import groupby
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import rows,save,read,shell_volume,GAMMA,B,C2
from cloud_prefix import clock_after,pinned_provenance
from refinement_cost import stamp


def stage_pair(start,mid,end,match,species,records):
    dt=float(match["dt"])
    key=f"x_chem_{species}"
    x0=start[key][0]
    xf=end[key][0]
    assert start["r"]==mid["r"]==end["r"] and start["r"][0]==0
    vol=shell_volume(*start["r"][:2])
    # Evaluate the two conserved products directly in decimal. This
    # also tests the differenced storage formula used by the Julia probe.
    prev=None
    for r,state,theta,h in zip(records,(mid,end),(.5,1.),(GAMMA*dt,C2*dt),strict=True):
        assert all(map(math.isfinite,r.values()))
        assert r["species"]==species and r["theta"]==theta and r["h"]==h
        assert r["x0"]==x0
        for f,k in (("rho","rho"),("T","T"),(key,"x")):
            assert r[k]==theta*state[f][0]+(1-theta)*start[f][0]
        for f,s in (("m0",start),("new",state)):
            # Equivalent factorizations of the spherical volume, then ρV.
            assert abs(r[f]-vol*s["rho"][0])<=5*math.ulp(r[f])
        assert r["mass"]==theta*r["new"]+(1-theta)*r["m0"]
        # The measured residual is storage plus transport minus production.
        assert abs(r["required"]-r["raw"]-r["residual"])<=8*math.ulp(
            max(abs(r[k]) for k in ("required","raw","residual")))
        assert r["linear"]==r["storage"]+r["new"]/r["mass"]/theta*r["q"]
        with localcontext() as ctx:
            ctx.prec=80
            m0=D(r["m0"])*D(x0)
            y=D(r["x"])+D(r["wide_q"])
            assert 0<y<1
            mx=D(r["new"])*(y if prev is not None else 2*y-D(x0))
            old=m0 if prev is None else prev+D(B)*(prev-m0)
            expected=(mx-old+D(h)*(D(r["adv"])+D(r["mix"])))/D(r["mass"])
            delta=abs(expected-D(r["kinetic"])-D(r["gap"]))
            # q, kinetic and gap each rounded once on CSV export. Account
            # for the TR coefficient two and subsequent BDF extrapolation.
            bound=math.ulp(r["kinetic"])+math.ulp(r["gap"])+sum(
                (1+B)*a["new"]/r["mass"]/a["theta"]*math.ulp(a["wide_q"]) for a in records)
            assert delta<=D(bound)
            prev=mx
    a,b=records
    def integrated(field):
        return math.fsum(((1+B)*a["mass"]*a[field],b["mass"]*b[field]))/b["new"]
    return dict(species=species,change=xf-x0,
                **{name:integrated(name) for name in ("raw","required","linear","kinetic","residual")},
                peak_delta=max(abs(r["wide_q"]) for r in records),
                peak_delta_error=max(abs(r["q"]-r["wide_q"]) for r in records),
                peak_linear_error=max(abs(r["linear"]-r["kinetic"]) for r in records),
                peak_root_residual=max(abs(r["gap"]) for r in records),
                peak_pressure_fraction=max(abs((r["p"]-r["p0"])/r["p0"]) for r in records),
                peak_energy_shift=max(abs(r["e"]-r["e0"]) for r in records))


def audit(root,prefix,staged,trials,sources,out,*,steps=None):
    if steps is not None:
        ledger={r["step"]:r for r in rows(prefix/"solver.csv")}
        matches=[dict(trial="archive",reference=k,step=k,dt=ledger[k]["dt_s"]) for k in steps]
    else:
        matches=rows(staged/"matches.csv")
    assert matches and len({(m["trial"],m["step"]) for m in matches})==len(matches)
    inputs={int(r["reference"]) for r in matches}
    if steps is not None:
        inputs |= {k-1 for k in inputs}
    pinned_provenance(root,prefix/"prefix.sha256",inputs)
    data=rows(sources/"rows.csv")
    results=[]
    groups=groupby(data,lambda r:(r["trial"],r["reference"],r["step"]))
    for m,((name,ref,step),block) in zip(matches,groups,strict=True):
        assert [name,ref,step]==[m[k] for k in ("trial","reference","step")]
        if steps is not None:
            p=staged/step
            entry=ledger[step]
            assert entry["mode"]=="trbdf2"
            previous=root/"ck"/f"ck_{int(step)-1:09d}.h5"
            file=root/"ck"/f"ck_{int(step):09d}.h5"
        else:
            trial=trials/name
            entry,=[r for r in rows(trial/"sequence.csv") if r["step"]==step]
            for k,v in (("dt","dt_s"),("niters","accepted_newton"),("gmres","gmres"),("err_est","err_est")):
                assert m[k]==entry[v]
            assert int(m["transfers"])==int(entry["transfers"])+int(entry["reuses"])
            p=staged/name/step
            previous=trial/f"trial-{int(step)-1}.h5"
            file=trial/f"trial-{step}.h5"
        subprocess.run(["h5diff","-q",file,p/"bins-1.h5"],check=True)
        c,t,start=read(previous,precise=True)
        d,_,mid=read(p/"tr-stage-only.h5",precise=True)
        e,u,end=read(file,precise=True)
        assert c==d==e
        assert u==clock_after(t,float(m["dt"]))==stamp(entry,"time")
        if steps is None:
            assert u==(float(m["time"]),float(m["time_lo"]))
        assert u==read(root/"ck"/f"ck_{int(ref):09d}.h5",precise=True)[1]
        records=[{key:float(x) for key,x in r.items() if key!="trial"} for r in block]
        precisions = (128,256,512) if steps is not None else (128,256)
        assert [r["bits"] for r in records]==[b for b in precisions for _ in range(12)]
        batches=[records[j:j+12] for j in range(0,len(records),12)]
        # Require the independently recomputed kinetic impulse to round
        # identically at both precisions before using it as a reference.
        for a,b in zip(*batches[-2:],strict=True):
            for key in a.keys()-{"bits","iters","gap","wide_q"}:
                assert a[key]==b[key]
        if steps is not None:
            # Verify the independent reconstruction against the residuals
            # that the coupled solver actually accepted, before scaling.
            for j,part in enumerate(("tr","bdf")):
                central=rows(p/(part+"-species.csv"))[:2]
                for (species,i),measured in zip((("H2",2),("HD",6)),central,strict=True):
                    source=batches[-1][6*j+i-1]
                    assert measured["species"]==species and measured["shell"]=="1"
                    assert measured["reported"]==measured["newton"]
                    assert float(measured["dt"])==source["h"] and float(measured["mass"])==source["mass"]
                    assert source["h"]*float(measured["newton"])/source["mass"]==source["residual"]
        for s in range(1,7):
            results_by_bits=[stage_pair(start,mid,end,m,s,seq[s-1::6]) for seq in batches]
            coarse,fine=results_by_bits[-2:]
            extras={}
            if steps is not None:
                extras["initial_shift"]=abs(results_by_bits[0]["kinetic"]-fine["kinetic"])
            results.append(dict(trial=name,reference=ref,step=step,**fine,
                                precision_shift=abs(coarse["kinetic"]-fine["kinetic"]),**extras))
    save(out,results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:2]==["--archive"]:
        if len(sys.argv)<8:
            raise SystemExit("Expected --archive RUN PREFIX TRACE SOURCES CSV STEP [STEP ...]")
        audit(*map(Path,sys.argv[2:5]),None,*map(Path,sys.argv[5:7]),steps=sys.argv[7:])
    else:
        audit(*map(Path,sys.argv[1:]))
