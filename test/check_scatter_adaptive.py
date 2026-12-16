"""Check the coupled predictor against independent high-iteration proposals.

The scalar response is a separate frozen-coefficient diagnostic. It
does not alter the moments, source or angular field in the proposals.
"""
from pathlib import Path
import math
import sys

from check_stream_transition import audit, digest, numeric, rows, save
from cloud_ir_profile import weights


def local_response(tau, incident, forcing):
    """Return the endpoint and interval mean of y' = forcing - tau*y on [0,1]."""
    w,v = weights(tau)
    return math.exp(-tau)*incident+w*forcing, w*incident+v*forcing


def diagnosis(d, s):
    # True absorption removes radiation energy. Elastic scattering does not.
    # Isolate the response to the extra transported power, keeping the
    # inherited difference separate from this particular solution.
    tau = d["h"]*(d["chi"]-s["scatter"])
    forcing = -d["div_erg"]/d["volume"]
    end,mean = local_response(tau,0.,forcing)
    assert math.isclose(end+tau*mean,forcing,rel_tol=8*math.ulp(1.))
    return dict(step=int(d["step"]),stage=int(d["i"]),zone=int(d["k"]),tau=tau,
                raw=forcing,endpoint=end,mean=mean,absorption=tau*mean,
                raw_fraction=forcing/(d["bath"]+d["angular"]),
                endpoint_fraction=end/(d["bath"]+d["angular"]),
                mean_fraction=mean/(d["bath"]+d["mean"]))


def absorption_table(candidate, scripts):
    data = rows(candidate/"absorbed.csv")
    assert len(data)==3
    assert all(r["driver"]==digest(scripts/"stream_mixed_absorption.jl") for r in data)
    table = {(int(r["step"]),int(r["i"]),int(r["k"])):float(r["erg"]) for r in data}
    assert sorted(table)==[(231,2,k) for k in (28,29,30)]
    return table


def check(series, parent, candidate, out, *, absorption=False):
    scripts = Path(__file__).resolve().parents[1]/"scripts"
    work = rows(candidate/"adaptive.csv")
    assert [int(r["step"]) for r in work]==[230,231]
    extra = numeric(candidate/"scatter.csv")
    assert len(extra)==400
    assert (candidate/"absorbed.csv").exists()==absorption
    absorbed = absorption_table(candidate,scripts) if absorption else None
    if absorption:
        for name in ("budget.csv","faces.csv","proposal.csv"):
            assert digest(candidate/"step-230"/name)==digest(parent/"acceleration/coupled/step-230"/name)
    summary,ledger,probe = [],[],[]
    for m in work:
        step = int(m["step"])
        assert m["driver"]==digest(scripts/"stream_scatter_adaptive.jl")
        assert m["method"]==digest(scripts/"ir_scatter_acceleration.jl")
        assert float(m["tol"])==1e-6 and int(m["limit"])==25
        assert 2<=int(m["peak"])<=int(m["limit"])
        assert 2*int(m["calls"])<=int(m["sweeps"])<=int(m["calls"])*int(m["peak"])
        tag = f"step-{step}"
        ref = parent/("acceleration/coupled" if absorption else "eight")/tag
        trial = candidate/tag
        ledger.extend(audit(trial,series,step,absorbed=absorbed))
        base, = rows(ref/"proposal.csv")
        result, = rows(trial/"proposal.csv")
        assert all(base[key]==result[key] for key in ("time","time_lo","dt","parent","requested"))
        data = numeric(trial/"budget.csv")
        high = numeric(ref/"budget.csv")
        for stage in (1,2):
            def select(table):
                return [r for r in table if r["step"]==step and r["i"]==stage]
            d,h,s = map(select,(data,high,extra))
            assert len(d)==len(h)==len(s)==100
            assert len({(r["pass"],r["defect"]) for r in s})==1
            worst = 0.
            for k,(a,b,c) in enumerate(zip(d,h,s,strict=True),1):
                assert a["k"]==b["k"]==c["k"]==k
                assert a["h"]==b["h"] and a["bath"]==b["bath"]
                assert a["stored"]==b["stored"] or stage==2
                assert c["scatter"]>=0 and c["seed"]>=-a["bath"]
                delta = c["seed"]-a["mean"]
                assert a["scatter_erg"]==a["h"]*a["volume"]*c["scatter"]*delta
                worst=max(worst,a["h"]*c["scatter"]*abs(delta)/(a["bath"]+a["angular"]))
                if a["div_erg"]!=0:
                    estimate=diagnosis(a,c)
                    if absorption:
                        actual=absorbed[step,stage,k]
                        assert math.isclose(actual,a["volume"]*estimate["absorption"],
                                            rel_tol=32*math.ulp(1.))
                        total=a["bath"]+a["angular"]
                        new=(a["scalar"]-a["angular"])-(a["prior"]-a["stored"])
                        estimate.update(applied_erg=actual,new_fraction=new/total,
                            excess_fraction=(new-estimate["endpoint"])/total,
                            scattering_fraction=-a["scatter_erg"]/(a["volume"]*total))
                    probe.append(estimate)
            assert worst==s[0]["defect"]<=float(m["tol"])
            assert 2<=s[0]["pass"]<=int(m["peak"])
            def distance(key):
                return max(abs(a[key]-b[key])/(b["bath"]+b[key]) for a,b in zip(d,h,strict=True))
            summary.append(dict(step=step,stage=stage,passes=int(s[0]["pass"]),defect=worst,
                angular=distance("angular"),mean=distance("mean"),scalar=distance("scalar")))
    assert [(r["step"],r["stage"],r["zone"]) for r in probe]==[(231,2,k) for k in (28,29,30)]
    out.mkdir()
    save(out/"compared.csv",summary)
    save(out/"ledger.csv",ledger)
    save(out/"response.csv",probe)


if __name__=="__main__":
    absorption = sys.argv[1:2]==["--absorption"]
    args = sys.argv[2:] if absorption else sys.argv[1:]
    if not __debug__ or len(args)!=4:
        raise SystemExit("Expected [--absorption] SERIES TRANSITION_DIR ADAPTIVE NEW_DIR")
    check(*map(Path,args),absorption=absorption)
