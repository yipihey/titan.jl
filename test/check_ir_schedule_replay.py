"""Verify five Run 93 replays and separate step size from solver arithmetic."""
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys

from check_envelope_energy import audit
from check_exchange_install import compare, records, require, rows, save, spectrum, verify_window
from check_exchange_span import report
from cloud_ray_balance import balance, history, weights
from compare_cloud_states import read


def check(root,folder,out):
    source=root/"to270/window"
    baseline={"direct":root/"to270/direct","both":root/"to270/both","matched":root/"match270"}
    # Verify pinned inputs, the two free replays and every matched interval.
    list(report(root/"to270",244,270,baseline,allow_be=True,matched=("matched","both")))
    cases={name:d/"bins-1" for name,d in baseline.items() if name!="both"}
    target={"anchored":"matched","shape-direct":"direct","shape-matched":"matched"}
    for name,ref in target.items():
        trial=folder/name/"bins-1"
        keys={int(e["step"]):e for e in rows(cases[ref]/"steps.csv")}
        faces={int(e["step"]):int(e["j_surface"])-1 for e in rows(cases[ref]/"diagnostics.csv")}
        saved=verify_window(source,trial,244,max(keys),1,keys,faces,control=False,replay=cases[ref])
        require(len(saved)==len(keys) and all(e["accepted"]==1 for e in saved),
                "Additional subdivisions prevent a schedule comparison")
        cases[name]=trial
    _,_,initial=read(source/"ck/ck_000000244.h5")
    grid=weights(initial["r"])
    bath=Decimal(float(records(folder/"frozen/medium.csv")[0]["bath"]))
    diagnostics=[]
    totals=[]
    ends={}
    profiles=[]
    for name,d in cases.items():
        events=records(d/"steps.csv")
        energy,_,_=audit(source,d,"both" if name=="anchored" else name)
        budget=list(rows(d/"radiation_budget.csv"))
        groups=spectrum(d,budget)
        for event in events:
            i=int(event["step"])
            f=d/f"step-{i}.h5"
            _,_,state=read(f)
            stats=balance(bath,grid,history(f,len(grid)),state["E_1"],state["ir_lo"])
            diagnostics.append(dict(case=name,step=i,**stats))
            if name in target:
                ref=target[name]
                profiles.extend(dict(first=ref,second=name,step=i,**p)
                                for p in compare(cases[ref]/f.name,f))
        ends[name]=f
        def count(key):
            return sum(int(e[key]) for e in events)
        totals.append(dict(case=name,steps=len(events),retries=count("retries"),
            accepted_newton=count("newton"),gmres=count("gmres"),transfers=count("transfers"),
            wall_s=math.fsum(float(e["wall_s"]) for e in events),
            warm_s=math.fsum(float(e["wall_s"]) for e in events[1:]),
            peak_rss=max(int(e["peak_rss"]) for e in events),
            imbalance_erg=math.fsum(abs(e["original_erg"]) for e in energy),
            escaped_erg=math.fsum(e["h2_escaped_erg"] for e in rows(d/"conservation.csv")),
            radiation_erg=math.fsum(e["absolute_erg"] for e in budget),**groups))
    for a,b in (("direct","matched"),("shape-direct","shape-matched")):
        profiles.extend(dict(first=a,second=b,step="final",**p) for p in compare(ends[a],ends[b]))
    out.mkdir()
    save(out/"profiles.csv",profiles)
    save(out/"angles.csv",diagnostics)
    save(out/"work.csv",totals)


if __name__=="__main__":
    with localcontext() as context:
        context.prec=64
        check(*map(Path,sys.argv[1:]))
