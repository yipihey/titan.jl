"""Compare physical histories and the raw energy convention of the Run 98 trials."""
import argparse
from math import fsum
from pathlib import Path

from check_growth_window import trajectory
from check_compensated_exchange import interval, radiation
from check_hot_proposal import targets
from check_thermal_grid import profiles
from cloud_ledger_balance import rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import verify_same_start
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def report(data,out):
    root = data/"cloud"
    prev,original,dt = interval(root,(700,709,706))
    initial = data/"late"/"initial.h5"
    verify_same_start(checkpoint(root,706),initial,compensated_exchange=True)
    reference = iter(records(data/"reference.csv"))
    work,gaps,energy = [],[],[]
    for tag in ("late","factored","both"):
        prior = {}
        for n in (1,2,4):
            folder = data/tag/str(n)
            grid = targets(stamp(prev,"time"),dt,n)
            steps,end = trajectory(root,folder,706,prev,original,targets=grid,anchor=initial)
            check([stamp(s,"time") for s in steps]==grid,"Unmatched accepted clocks")
            stats = summary(tag,steps)
            del stats["wall_s"]
            check(stats["duration_s"]==dt,"Unequal elapsed time")
            work.append(dict(parts=n,**stats))
            check(len(list(radiation(steps,folder)))==n,"Incomplete continuum ledger")
            if tag!="late":
                terms = [t for t in rows(data/(tag+"-budget")/"terms.csv") if t["bins"]==n]
                for i,(s,t) in enumerate(zip(steps,terms,strict=True),1):
                    r = next(reference)
                    check((r["mode"],int(r["parts"]),int(r["seq"]))==(tag,n,i)
                          and float(r["raw"])==float(s["imbalance"])==t["imbalance"]
                          and float(r["src_net"])==float(s["src_net"])
                          and float(r["dE_tot"])+float(r["flux_work"])-float(r["src_net"])==float(r["imbalance"]),
                          "Unmatched reference ledger")
                    if tag=="factored":
                        check(all(float(r[k])==float(s[k]) for k in ("dE_tot","flux_work","imbalance")),
                              "Original energy control failed")
                    shift = t["reference_erg_g"]*t["mass_gap_g"] if tag=="both" else 0.
                    converted = t["imbalance"]+shift
                    # The reference EOS returns a rounded specific energy
                    # in either convention. Undo its endpoint discrepancy.
                    rounding = float(r["offset_rounding"]) if tag=="both" else 0.
                    measured = float(r["imbalance"])
                    energy.append(dict(mode=tag,parts=n,seq=i,raw=t["imbalance"],shift=shift,
                        converted=converted,remeasured=measured,offset_rounding=rounding,
                        remainder=fsum((converted,-measured,-rounding))))
                for label in (["late","factored"] if tag=="both" else ["late"]):
                    base = data/label/str(n)/end.name
                    gaps.extend(dict(base=label,mode=tag,parts=n,**r) for r in profiles(base,end))
            if n>1:
                gaps.extend(dict(base=tag,mode=tag,parts=n,**r) for r in profiles(prior[n//2],end))
            prior[n] = end
    check(next(reference,None) is None,"Unexpected reference record")
    out.mkdir()
    for name,table in (("work",work),("differences",gaps),("reference",energy)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("out",type=Path)
    report(**vars(parser.parse_args()))
