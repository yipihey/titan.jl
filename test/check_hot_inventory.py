"""Quantify gas energy rounding in two Run 98 replay windows."""
from math import fsum, isfinite
from pathlib import Path
import sys

from check_compensated_exchange import interval, radiation
from check_growth_window import trajectory
from check_hot_exchange_grid import check_calls
from check_thermal_grid import profiles
from cloud_ledger_balance import consistent, rows
from cloud_prefix import clock_after
from cloud_spectrum import check, checkpoint
from compare_cloud_states import checkpoint_config, read, verify_same_start
from compare_projection_window import records, save, summary
from refinement_cost import stamp

EARLY = ("late", "both")
LEVELS = {"late": (1,2,4), "both": (1,2,4), "fine": (1,2,4,8,16),
          "factored": (1,4,16), "paired": (1,4,16)}


def folder(root,mode,n):
    if mode in EARLY:
        return root/mode/"trial"/str(n)
    if mode=="fine":
        return root/("closure-855" if n<=4 else f"fine-{n}")/str(n)
    return root/mode/str(n)


def samples(root,mode):
    """Match both arithmetic precisions to the same shells, stages and clocks."""
    def source(bits):
        for row in records(root/"probe"/f"{mode}-{bits}.csv"):
            check(row.pop("mode")==mode,"Wrong trajectory")
            data = {k:float(v) for k,v in row.items() if v!="missing"}
            check(all(map(isfinite,data.values())),"Nonfinite sample")
            yield data
    pairs = iter(zip(source(128),source(192),strict=True))
    early = mode in EARLY
    if early:
        shells = iter(rows(root/mode/"budget/shells.csv"))
    case = root/mode if early else root/"retries/855/storage"
    config,_,initial = read(case/"initial.h5",precise=True)
    anchor = 706 if early else 855
    for n in LEVELS[mode]:
        steps = list(rows(folder(root,mode,n)/"sequence.csv"))
        check(len(steps)==n,"Wrong number of steps")
        for i,step in enumerate(steps,1):
            cfg,clock,state = read(folder(root,mode,n)/f"trial-{anchor+i}.h5",precise=True)
            check(cfg==config and clock==(step["time_s"],step["time_lo_s"]) and
                  step["step"]==anchor+i and len(state["T"])==101,"Unmatched state")
            cells = []
            for k in range(1,102):
                a,b = next(pairs)
                check(a.keys()==b.keys() and all((r["n"],r["i"],r["k"],r["imbalance"])==
                      (n,i,k,step["imbalance"]) for r in (a,b)),"Mismatched samples")
                check(all(a[key]==b[key] for key in ("mass","T","ychange","spacing","same_T","same_rho"))
                      and b["mass"]>0 and b["T"]>0 and b["spacing"]>0,"Changed state")
                check(("tr" in b)==("bdf" in b)==early,"Missing stage")
                drift = max(abs(state[f"Y_nuc_{j}"][k-1]-initial[f"Y_nuc_{j}"][k-1])
                            for j in range(1,20))
                check(b["T"]==state["T"][k-1] and b["ychange"]==drift,
                      "Abundance or temperature disagrees with checkpoint")
                b["precision"] = abs(a["change"]-b["change"])
                b["iso_precision"] = abs(a["isotope"]-b["isotope"])
                if mode not in ("both","paired"):
                    check(b["change"]==b["original"],"Unexpected reference shift")
                if early:
                    r = next(shells)
                    check((r["bins"],r["seq"],r["k"],r["T_K"])==(n,i,k,b["T"]),"Wrong shell")
                    consistent(fsum((b["tr"],b["bdf"])),b["change"],abs(b["tr"])+abs(b["bdf"]),3)
                    for stage in ("tr","bdf"):
                        b[stage+"_gas"] = r[stage+"_gas"]
                cells.append(b)
            yield n,i,step,cells
    check(next(pairs,None) is None and (not early or next(shells,None) is None),"Trailing samples")


def balances(root):
    totals,steps,stages = [],[],[]
    refs = iter(records(root/"both/reference.csv"))
    ledger = iter(rows(root/"both/budget/terms.csv"))
    for mode,levels in LEVELS.items():
        for n,i,step,cells in samples(root,mode):
            def total(key,group=cells):
                return fsum(r[key] for r in group)
            raw = step["imbalance"]
            wide = fsum((raw,total("change")))
            if mode=="both":
                ref = next(refs)
                check((int(ref["parts"]),int(ref["seq"]),float(ref["raw"]))==(n,i,raw),"Wrong reference")
                # Correct the two *storage* conventions separately. Mass
                # balance times the energy offset remains in the difference.
                reference_delta = fsum((float(ref["imbalance"]),total("original"),-wide))
                book = next(ledger)
                check((book["bins"],book["seq"],book["imbalance"])==(n,i,raw),"Wrong mass ledger")
                mass_term = book["reference_erg_g"]*book["mass_gap_g"]
                # The two independently evaluated storage corrections
                # must reconstruct the previous reference probe.
                terms = [r["original"] for r in cells]+[-r["change"] for r in cells]
                consistent(fsum(terms),float(ref["offset_rounding"]),fsum(map(abs,terms)),len(terms))
            else:
                reference_delta = mass_term = None
            outer = cells[-10:]
            steps.append(dict(mode=mode,n=n,i=i,raw=raw,wide=wide,
                isotope=total("isotope"),outer_isotope=total("isotope",outer),
                outer_change=total("change",outer),precision=total("precision"),
                iso_precision=total("iso_precision"),reference_delta=reference_delta,mass_term=mass_term,
                peak_y=max(r["ychange"] for r in cells),escape=step["escaped_erg"]))
            if mode in EARLY:
                for stage in ("tr","bdf"):
                    for band,group in (("inner",cells[:-10]),("outer",outer)):
                        values = [r[stage+"_gas"] for r in group]
                        revised = [v+r[stage] for v,r in zip(values,group,strict=True)]
                        stages.append(dict(mode=mode,n=n,i=i,stage=stage,band=band,
                            raw=fsum(values),wide=fsum(revised),raw_abs=fsum(map(abs,values)),
                            wide_abs=fsum(map(abs,revised))))
        for n in levels:
            data = [r for r in steps if r["mode"]==mode and r["n"]==n]
            check(len(data)==n,"Incomplete budget")
            row = dict(mode=mode,n=n)
            for key in ("raw","wide","isotope","outer_isotope","outer_change"):
                row[key] = fsum(r[key] for r in data)
                row[key+"_abs"] = fsum(abs(r[key]) for r in data)
            row.update(precision=fsum(r["precision"] for r in data),
                       iso_precision=fsum(r["iso_precision"] for r in data),
                       peak_y=max(r["peak_y"] for r in data),
                       escaped=fsum(r["escape"] for r in data))
            totals.append(row)
    check(next(refs,None) is None and next(ledger,None) is None,"Trailing references")
    return totals,steps,stages


def compare(root):
    source = root/"retry-input"
    prev,original,dt = interval(source,(852,860,855))
    case = root/"retries/855"
    start = case/"storage/initial.h5"
    verify_same_start(checkpoint(source,855),case/"exchange/initial.h5",compensated_exchange=True)
    verify_same_start(case/"exchange/initial.h5",start,compensated_density=True)
    config,epoch,_ = read(start,precise=True)
    check(epoch==stamp(prev,"time"),"Wrong start")
    work,gaps = [],[]
    for n in LEVELS["paired"]:
        grid = [clock_after(epoch,dt*(i/n)) for i in range(1,n+1)]
        for mode in ("fine","factored","paired"):
            path = folder(root,mode,n)
            steps,_ = trajectory(source,path,855,prev,original,targets=grid,anchor=start)
            check([stamp(s,"time") for s in steps]==grid,"Unequal intervals")
            stats = summary(mode,steps)
            del stats["wall_s"]
            check_calls(path,checkpoint_config(config)["solver"],steps,stats)
            peaks = list(radiation(steps,path))
            work.append(dict(n=n,**stats,peak_rad=max(float(p["relative"]) for p in peaks)))
            if mode!="fine":
                for i in range(1,n+1):
                    file = f"trial-{855+i}.h5"
                    for row in profiles(folder(root,"fine",n)/file,path/file):
                        gaps.append(dict(mode=mode,n=n,i=i,**row))
    return work,gaps


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    root,out = map(Path,sys.argv[1:])
    totals,steps,stages = balances(root)
    work,gaps = compare(root)
    out.mkdir()
    for name,data in (("totals",totals),("steps",steps),("stages",stages),
                      ("work",work),("profiles",gaps)):
        save(out/(name+".csv"),data)
