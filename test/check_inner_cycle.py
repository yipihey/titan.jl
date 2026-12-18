"""Verify each shell of the H₂–HD replay and compare the same physical sphere."""
from decimal import Decimal, localcontext
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from check_hd_cycle import check_sample, f32
from check_inner_collapse import differences, interpolate
from cloud_chemistry import D0_H2, measure
from cloud_common_time import bracket, clock, history, time
from cloud_neutral_pool import assess
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume
from compare_projection_window import records, save

D0_HD = 4.51383 * 1.602176634e-12
RATES = ("h2_three","hd_three","exchange","ionic","h2_net","hd_net","steady_current",
         "rev_current","fwd_current","assoc_current")


def pool_differences(cells):
    """Maximum absolute sensitivity of a neutral pool fraction over the inner shells."""
    with localcontext() as ctx:
        ctx.prec = 50
        tests = [assess({k:Decimal(v) for k,v in r.items()}) for _,r in cells]
    return {"max_abs_"+k:max(abs(float(t[k])) for t in tests)
            for k in tests[0] if k.endswith("_delta")}


def audit(root,path,shells,ions=None):
    if not __debug__:
        raise RuntimeError("Run the independent cycle checks with assertions enabled")
    states,_ = history(root/"pin")
    steps = sorted(int(p.stem[3:]) for p in (root/"ck").glob("ck_*.h5"))
    check(len(steps)>1,"Missing chemistry samples")
    pinned_provenance(root,root/"pin/prefix.sha256",steps)
    check(steps[0]==0,"Missing grid anchor")
    totals = {}
    summary = []
    if ions is not None:
        from ion_cycle import diagnose
        charged = iter(records(ions))
    groups = groupby(records(path),lambda r:int(r["step"]))
    for k,(step,rows) in zip(steps[1:],groups,strict=True):
        check(k==step,"Unpaired chemistry step")
        snap = snapshot(root,k)
        r = snap.state["r"]
        tick = clock(states[k])
        check((snap.time,snap.time_lo)==tick and r[0]==0,"Clock or centre changed")
        stamp = dict(step=k,t_s=tick[0],dt_s=float(states[k]["dt_s"]))
        cells = []
        indicators = []
        for i,entry in zip(range(shells),rows,strict=True):
            row = {key:float(v) for key,v in entry.items()}
            check(all(map(isfinite,row.values())) and row["time_lo_s"]==tick[1]
                  and row["shell"]==i+1,"Invalid shell or epoch")
            check_sample(entry,measure(snap.frame,stamp,snap.state,i),k)
            fitted = (row["e"]/row["nH2"])/(row["f"]/row["nH"])
            check(f32(fitted)==f32(row["fitted"]) and
                  row["fitted"]/row["required"]==row["ratio"],"Exchange ratio mismatch")
            if ions is not None:
                extra = next(charged,None)
                check(extra is not None,"Missing ion sample")
                row,values = diagnose(row,{k:float(v) for k,v in extra.items()},
                                      snap.state["x_chem_1"][i],snap.state["x_chem_5"][i])
                indicators.append(values)
            cells.append((shell_volume(r[i],r[i+1]),row))
        fields = RATES if ions is None else cells[0][1].keys()
        total = {key:fsum(vol*c[key] for vol,c in cells) for key in fields}
        if ions is None:
            # Binding power is already represented by the EOS. This diagnostic
            # omits ionization and thermal excitation and is never added as heat.
            total["molecular_binding_erg_s"] = D0_H2*total["h2_net"]+D0_HD*total["hd_net"]
            ratios = [c["ratio"] for _,c in cells]
            summary.append(dict(grid=root.name,step=k,ratio_min=min(ratios),ratio_max=max(ratios),
                                **pool_differences(cells)))
        else:
            limits = {}
            for key in indicators[0]:
                samples = [v[key] for v in indicators]
                if key.endswith("_straddles"):
                    limits[key] = int(sum(samples))
                else:
                    limits[key+"_min"] = min(samples)
                    limits[key+"_max"] = max(samples)
            summary.append(dict(grid=root.name,step=k,**limits))
        totals[k] = total
    if ions is not None:
        check(next(charged,None) is None,"Unexpected ion sample")
    return states,totals,r[shells],summary


def compare(data,cycles,report,ions=None):
    def grid(n,shells):
        extra = None if ions is None else ions/f"ions{n}.csv"
        return audit(data/f"cloud{n}",cycles/f"cycle{n}.csv",shells,extra)
    base,x,r,a = grid(101,36)
    fine,y,s,b = grid(137,72)
    check(r==s,"Different integration volumes")
    rows,matched = [],[]
    for age in records(report/"ages.csv"):
        k = int(age["step"])
        t = time(base[k])
        lo,hi,w = bracket(fine,t)
        check((lo,hi,float(w))==(int(age["left"]),int(age["right"]),float(age["weight"]))
              and clock(base[k])==clock(age),"Unmatched age")
        width = time(fine[hi])-time(fine[lo])
        offsets = [float((time(fine[i])-time(fine[lo]))/width) for i in (lo-1,hi+1)]
        values = interpolate(x[k],y[lo-1],y[lo],y[hi],y[hi+1],w,*offsets)
        for diff in differences(values,x[k]):
            rows.append(dict(logn=age["logn"],r_cm=r,**diff))
        if "coarse_weight" in age:
            j = int(age["fine_cross"])
            wc,wf = (float(age[p+"_weight"]) for p in ("coarse","fine"))
            check(0<=wc<=1 and 0<=wf<=1,"Density match outside bracket")
            # Integrate each signed rate on the native grid before interpolation.
            for field in x[k]:
                coarse = x[k-1][field]+wc*(x[k][field]-x[k-1][field])
                refined = y[j-1][field]+wf*(y[j][field]-y[j-1][field])
                matched.append(dict(logn=age["logn"],r_cm=r,field=field,base=coarse,
                                    fine=refined,change=refined-coarse))
    suffix = "" if ions is None else "_ions"
    if matched:
        save(report/f"matched_cycle{suffix}.csv",matched)
    save(report/f"cycle{suffix}.csv",rows)
    save(report/f"pools{suffix}.csv",a+b)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
