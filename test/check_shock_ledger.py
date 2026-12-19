"""Reconcile Run 104's accepted energy rows and the isolated split-reference trial."""
import argparse
from math import fsum, inf, isfinite
from pathlib import Path

from check_formation_split import collect, verified_groups
from check_formation_transport import closure
from check_hot_ledger import group_budget
from check_precision_storage import samples
from check_refined_balance import check_terms
from cloud_ledger_balance import consistent, rows
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import compare, read
from compare_projection_window import records, save

START = 1947
BINS = (1,2,4,8)
NZ = 101
OUTER = 91


def total(data,key):
    return fsum(r[key] for r in data)


def gross(data,key):
    return fsum(abs(r[key]) for r in data)


def endpoints(root,tables,n,steps):
    terms,cells,groups,scales,refs = [[x for x in table if x["bins"]==n] for table in tables]
    folder = root/"held"/f"bins-{n}"
    radiation = list(rows(folder/"radiation_budget.csv"))
    wide = list(rows(root/"wide"/f"{n}-192.csv"))
    check(len(terms)==n and len(cells)==len(scales)==len(wide)==len(refs)==n*NZ
          and len(groups)==6*n*NZ,"Incomplete spatial reconstruction")
    _,_,a = read(checkpoint(root/"input",START),precise=True)
    for i,(t,s,r) in enumerate(zip(terms,steps,radiation,strict=True),1):
        step = START+i
        check(t["step"]==1948 and t["seq"]==i and s["step"]==r["step"]==step
              and t["dt_used"]==s["dt_s"]==r["dt_s"] and s["imbalance"]==t["imbalance"]
              and s["flux_work"]==t["flux_work"] and s["h2_held_erg"]==t["held_erg"]
              and s["h2_escaped_erg"]==t["escaped_erg"],"Changed step ledger")
        low,high = NZ*(i-1),NZ*i
        shells,cloud = cells[low:high],groups[6*low:6*high]
        check_terms(t,shells,nz=NZ)
        _,_,b = read(folder/f"step-{step}.h5",precise=True)
        check(a["r"]==b["r"] and all(x["seq"]==i and x["step"]==1948 for x in cloud),"Bad grid")
        power = group_budget(cloud,r,a,b)
        consistent(t["radiation"],r["signed_erg"],power,2*len(cloud))
        for j,c in enumerate(shells):
            w,f,h = wide[low+j],refs[low+j],scales[low+j]
            check(f["seq"]==h["seq"]==i and f["k"]==h["k"]==c["k"]==w["k"]
                  and f["T"]==c["T_K"]==w["T"]==b["T"][j] and f["mass"]==w["mass"]
                  and f["dT"]==b["T"][j]-a["T"][j] and w["step"]==step,"Misaligned shell")
            closure([w["native_gap"],-w["shifted_gap"],-f["gap"]],
                    abs(w["native_gap"])+abs(w["shifted_gap"])+abs(f["gap"]))
            closure([f["fixed"],-f["change"],-f["gap"]],
                    abs(f["fixed"])+abs(f["change"])+abs(f["gap"]))
            if j+1>=OUTER:
                check(h["tr_combined"]==h["bdf_combined"]==0,"Outer gas row includes radiation")
            gas = fsum((c["tr_gas"],c["bdf_gas"]))
            rad = fsum(x[q] for x in cloud[6*j:6*j+6] for q in ("tr","bdf"))
            yield dict(bins=n,seq=i,k=j+1,net=gas+rad,gas=gas,radiation=rad,
                       flat=int(c["upper_delta"]==c["lower_delta"]==0),same_T=c["same_T"],
                       spacing=f["spacing"],shifted_spacing=f["shifted_spacing"],
                       native_gap=w["native_gap"],shifted_gap=w["shifted_gap"],isotope=w["isotope"],
                       tangent_spread=f["forward"]-f["backward"],thermal=f["thermal"])
        a = b


def baseline(root,tables,n):
    folder = root/"held"/f"bins-{n}"
    steps = []
    for i,(raw,e) in enumerate(zip(records(folder/"steps.csv"),rows(folder/"conservation.csv"),strict=True),1):
        s = {k:float(v) for k,v in raw.items() if k!="cap"}
        check(all(map(isfinite,s.values())) and float(raw["cap"])==(inf if n==1 else s["dt_s"]),
              "Unexpected step cap")
        check(s["step"]==e["step"]==START+i and s["retries"]==0
              and e["dE_tot"]+e["flux_work"]-e["src_net"]==e["imbalance"],"Wrong ledger")
        steps.append({**s,**e})
    store = list(samples(root/"input",folder,root/"wide",steps,start=START,name=str(n),
                         shifted=False,prefix="step-"))
    zones = list(endpoints(root,tables,n,steps))
    result = []
    for i,(s,p) in enumerate(zip(steps,store,strict=True),1):
        cells = [x for x in zones if x["seq"]==i and x["k"]>=OUTER]
        result.append(dict(**p,time_s=s["time_s"],time_lo_s=s["time_lo_s"],flux_work=s["flux_work"],
                           accepted_newton=s["newton"],gmres=s["gmres"],transfers=s["transfers"],
                           outer=total(cells,"gas"),native=p["reported"],native_flux=s["flux_work"]))
    return result,zones


def summary(name,data):
    scale = gross(data,"native_flux")
    return dict(path=name,steps=len(data),seconds=total(data,"dt_s"),newton=total(data,"accepted_newton"),
                gmres=total(data,"gmres"),transfers=total(data,"transfers"),flux_abs=scale,
                original=total(data,"original"),original_abs=gross(data,"original"),
                native=total(data,"native"),native_abs=gross(data,"native"),
                wide=total(data,"wide"),wide_abs=gross(data,"wide"),wide_relative=gross(data,"wide")/scale,
                outer_gas=total(data,"outer"),isotope=total(data,"isotope"),
                precision=total(data,"precision"),iso_precision=total(data,"iso_precision"),
                mass_gap_g=total(data,"mass_gap_g"),peak_dY=max(s["peak_dY"] for s in data),
                peak_dX=max(s["peak_dX"] for s in data))


def audit(root,out,*,paired=True):
    source = root/"input"
    pinned_provenance(source,source/"pin"/"prefix.sha256",range(START,1949))
    _,end,_ = read(checkpoint(source,1948),precise=True)
    out.mkdir()
    tables = [list(rows(root/"terms"/f"{name}.csv")) for name in ("terms","shells","groups","scales")]
    tables.append(list(rows(root/"reference.csv")))
    check(all(len(table)==sum(BINS)*count for table,count in zip(tables,(1,NZ,6*NZ,NZ,NZ),strict=True)),
          "Wrong number of rows")
    results,spatial,detail = [],[],[]
    for n in BINS:
        control,zones = baseline(root,tables,n)
        check((control[-1]["time_s"],control[-1]["time_lo_s"])==end and len(control)==n,
              "Missed endpoint")
        results.append(summary(f"bins-{n}",control))
        outer = [x for x in zones if x["k"]>=OUTER]
        by_shell = [total([x for x in zones if x["k"]==k],"net") for k in range(1,NZ+1)]
        peak = max(range(NZ),key=lambda k:abs(by_shell[k]))
        data = [r for r in tables[0] if r["bins"]==n]
        components = {k:total(data,k) for k in ("gas","radiation","gas_store","rad_store",
                                              "line","gravity","momentum","remainder")}
        spatial.append(dict(bins=n,**components,net=total(zones,"net"),outer=total(outer,"net"),
                       last_four=fsum(by_shell[-4:]),peak_shell=peak+1,peak=by_shell[peak],
                       outer_count=len(outer),flat=total(outer,"flat"),same_T=total(outer,"same_T"),
                       spacing=total(outer,"spacing"),shifted_spacing=total(outer,"shifted_spacing"),
                       native_gap_abs=gross(zones,"native_gap"),shifted_gap_abs=gross(zones,"shifted_gap"),
                       tangent_spread_abs=gross(outer,"tangent_spread"),thermal_abs=gross(outer,"thermal")))
        detail.extend(control)
    save(out/"partition.csv",spatial)
    save(out/"control.csv",detail)
    if paired:
        folder = root/"paired"
        collect(source,root,root/"probe",out/"trial",["paired"],start=START,finish=1948)
        trial = verified_groups(out/"trial"/"steps.csv")["paired"]
        comparisons = []
        check(len(control)==8,"Expected eight matched substeps")
        for i,(s,t) in enumerate(zip(control,trial,strict=True),1):
            check(all(s[k]==t[k] for k in ("step","time_s","time_lo_s","dt_s"))
                  and t["rejected_newton"]==t["rejected_error"]==0,"Different trial schedule")
            for ref,alt in (("tr-only","tr"),("step","trial")):
                name = f"-{START+i}.h5"
                for diff in compare(root/"held"/"bins-8"/(ref+name),folder/(alt+name)):
                    comparisons.append(dict(seq=i,stage=alt,**diff))
        save(out/"differences.csv",comparisons)
        maxima = []
        for field in sorted({x["field"] for x in comparisons}):
            series = [x for x in comparisons if x["field"]==field]
            check(len(series)==2*len(trial),"Incomplete field comparison")
            peak = max(series,key=lambda x:x["max_abs"])
            maxima.append(dict(field=field,seq=peak["seq"],stage=peak["stage"],max_abs=peak["max_abs"],
                               relative_sup=max((x["relative_sup"] for x in series
                                                 if x["relative_sup"] is not None),default=None)))
        save(out/"maxima.csv",maxima)
        results.append(summary("paired",trial))
    save(out/"summary.csv",results)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--baseline",action="store_true")
    args = parser.parse_args()
    audit(args.root,args.out,paired=not args.baseline)
