"""Verify Run 93 adaptive envelope experiments through the exact step-270 clock."""
from pathlib import Path
import math
import sys

from check_envelope_energy import audit
from check_exchange_install import compare, records, require, rows, save, spectrum
from check_exchange_span import path, report


def check(folder,out,matched=None):
    source=folder/"window"
    arms={"direct":folder/"direct","both":folder/"both"}
    if matched is not None:
        arms["matched"]=matched
    work=list(report(folder,244,270,arms,allow_be=True,
                     matched=("matched","both") if matched is not None else None))
    profiles=[]
    steps=[]
    budgets=[]
    files={"original":path(source,270)}
    for arm,base in arms.items():
        root=base/"bins-1"
        events=records(root/"steps.csv")
        energy,_,_=audit(source,root,arm)
        if arm=="matched":
            other=records(arms["both"]/"bins-1/steps.csv")
            endpoints={e["ref"]:e for e in events}
            for b in other:
                a=endpoints[b["step"]]
                require(all(a[k]==b[k] for k in ("time_s","time_lo_s")),"Missed target clock")
                ref=root/f"step-{a['step']}.h5"
                target=arms["both"]/"bins-1"/f"step-{b['step']}.h5"
                profiles.extend(dict(baseline=arm,arm="both",**r)
                                for r in compare(ref,target))
        steps.extend(energy)
        last=energy[-1]["step"]
        files[arm]=root/f"step-{last}.h5"
        rad=list(rows(root/"radiation_budget.csv"))
        groups=spectrum(root,rad)
        def absolute(key):
            return math.fsum(abs(e[key]) for e in energy)
        budgets.append(dict(arm=arm,capped=sum(float(e["cap"])<float(e["proposal"]) for e in events),
            original_absolute_erg=absolute("original_erg"),fixed_absolute_erg=absolute("fixed_erg"),
            thermal_absolute_erg=absolute("thermal"),
            observed_mass_gap_g=math.fsum(e["observed_gap"] for e in energy),
            radiation_absolute_erg=math.fsum(r["absolute_erg"] for r in rad),**groups))
        for baseline,ref in files.items():
            if baseline!=arm and not (arm=="matched" and baseline=="both"):
                profiles.extend(dict(baseline=baseline,arm=arm,**r) for r in compare(ref,files[arm]))
    require(all(math.isfinite(r["solver_s"]) and r["solver_s"]>0 for r in work),"Invalid timing")
    out.mkdir()
    for name,data in (("cost",work),("steps",steps),("balances",budgets),("profiles",profiles)):
        save(out/(name+".csv"),data)


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
