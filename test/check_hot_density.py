"""Check density storage against the matched Run 98 controls at equal clocks."""
import csv
from math import fsum
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from check_compensated_exchange import interval, radiation
from check_hot_ledger import audit, density_change
from check_hot_proposal import targets
from check_thermal_grid import profiles
from cloud_ledger_balance import rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, verify_same_start
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def check_replay(data,run):
    """Check old-format controls and the new-format cold continuation."""
    for mode in ("late","both"):
        for n in (1,2,4):
            prior = data/mode/str(n)
            current = run/mode/"control"/str(n)
            for i in range(1,n+1):
                name = f"trial-{706+i}.h5"
                subprocess.run(["h5diff","-q",prior/name,current/name],check=True)
            for name in ("sequence.csv","radiation.csv"):
                check((prior/name).read_bytes()==(current/name).read_bytes(),"Control changed")
    previous = run/"late"/"trial"/"4"
    fresh = run/"repeat"
    for i in (709,710):
        name = f"trial-{i}.h5"
        subprocess.run(["h5diff","-q",previous/name,fresh/name],check=True)
    for name in ("sequence.csv","radiation.csv"):
        saved,new = (list(records(root/name)) for root in (previous,fresh))
        check(len(saved)==4 and len(new)==2,"Incomplete continuation")
        for j,(a,b) in enumerate(zip(saved[2:],new,strict=True)):
            if name=="sequence.csv":
                a["goal"]=str(j+1)
                if j==0:
                    a["transfers"]=str(int(a["transfers"])+1)
                    a["reuses"]=str(int(a["reuses"])-1)
            check(a==b,"Unexpected change in restart records")


def report(data,run,out):
    check_replay(data,run)
    root = data/"cloud"
    prev,original,dt = interval(root,(700,709,706))
    prior = data/"late"/"initial.h5"
    verify_same_start(checkpoint(root,706),prior,compensated_exchange=True)
    work,totals,zones,gaps,reference,costs = [],[],[],[],[],[]
    with (run/"both"/"reference.csv").open() as f:
        eos = iter(list(csv.DictReader(f)))
    for mode in ("late","both"):
        folder = run/mode
        initial = folder/"initial.h5"
        verify_same_start(prior,initial,compensated_density=True)
        _,_,a = read(initial,precise=True)
        for arm in ("control","trial"):
            base = data/mode if arm=="control" else folder/arm
            tag = "original" if mode=="late" else mode
            cells = []
            budgets = list(audit(data,tag,cells,trial=base if arm=="trial" else None))
            zones.extend(dict(r,mode=mode,arm=arm) for r in cells)
            for n,book in zip((1,2,4),budgets,strict=True):
                check(n==book["parts"],"Substep count")
                grid = targets(stamp(prev,"time"),dt,n)
                source = prior if arm=="control" else initial
                levels = base/str(n)
                steps,end = trajectory(root,levels,706,prev,original,anchor=source,targets=grid)
                check([stamp(s,"time") for s in steps]==grid,"Unmatched clocks")
                check(len(list(radiation(steps,levels)))==n,"Missing group budgets")
                stats = summary(arm,steps)
                del stats["wall_s"]
                check(stats["duration_s"]==dt,"Wrong comparison interval")
                work.append(dict(mode=mode,parts=n,**stats))
                samples = list(rows(folder/arm/str(n)/"cost.csv"))
                check(len(samples)==n,"Incomplete timing records")
                for i,cost in enumerate(samples,1):
                    check(cost["step"]==706+i and cost["wall_s"]>0,"Invalid timing sample")
                    costs.append(dict(mode=mode,arm=arm,parts=n,seq=i,**cost))
                _,_,b = read(end,precise=True)
                rounded = {k:v for k,v in b.items() if k!="rho_lo"}
                tail = float(density_change(rounded,b))
                outer = [r for r in cells if r["bins"]==n and r["k"]>=92]
                absolute = fsum(abs(r[q+"_gas"]) for r in outer for q in ("tr","bdf"))
                shell = {k:fsum(r["mass_gap_g"] for r in outer if r["k"]==k) for k in range(92,102)}
                peak = max(shell,key=lambda k:abs(shell[k]))
                totals.append(dict(book,mode=mode,arm=arm,tail_g=tail,
                                   rounded_gap_g=book["mass_gap_g"]-tail,outer_abs_gas=absolute,
                                   outer_mass_abs=fsum(abs(r["mass_gap_g"]) for r in outer),
                                   outer_peak_shell=peak,outer_peak_g=shell[peak],
                                   outer_max_spacings=max(abs(r["mass_gap_g"])/r["mass_spacing_g"]
                                                          for r in outer)))
                if arm=="control":
                    continue
                left = data/mode/str(n)/end.name
                gaps.extend(dict(mode=mode,parts=n,**r)
                            for r in profiles(left,end,compensated_density=True))
                if mode=="both":
                    terms = [t for t in rows(folder/"budget"/"terms.csv") if t["bins"]==n]
                    for i,(t,s) in enumerate(zip(terms,steps,strict=True),1):
                        r = next(eos)
                        check((r["mode"],int(r["parts"]),int(r["seq"]))==(mode,n,i)
                              and float(r["raw"])==float(s["imbalance"])==t["imbalance"]
                              and float(r["src_net"])==float(s["src_net"])
                              and float(r["dE_tot"])+float(r["flux_work"])-float(r["src_net"])==float(r["imbalance"]),
                              "Unmatched EOS probe")
                        converted = t["imbalance"]+t["reference_erg_g"]*t["mass_gap_g"]
                        measured,rounding = float(r["imbalance"]),float(r["offset_rounding"])
                        reference.append(dict(parts=n,seq=i,raw=t["imbalance"],converted=converted,
                                              measured=measured,rounding=rounding,
                                              remainder=fsum((converted,-measured,-rounding))))
    check(next(eos,None) is None,"Unexpected reference row")
    out.mkdir()
    for key,table in (("profiles",gaps),("work",work),("energy",totals),
                      ("zones",zones),("reference",reference),("costs",costs)):
        save(out/(key+".csv"),table)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    report(*map(Path,sys.argv[1:]))
