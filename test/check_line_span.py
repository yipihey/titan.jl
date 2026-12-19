"""Measure solver effort and profile changes on a shared physical interval.

Use cloud_prefix pins. Collect samples from original checkpoints with
--sources BASE TRIAL. The small sample table suffices for offline replay.
"""
import argparse
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median
import tomllib

from check_managed_trial import step_rows
from cloud_common_time import bracket, clock, enclosed_mass, history, time, work
from cloud_prefix import file_digest, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import check_enabled, checkpoint_config, read, verify_same_start
from compare_projection_window import records, save


def step(row):
    return int(float(row["step"]))


def verify_join(base, trial, first):
    a,b = (json.loads((p/"provenance.json").read_bytes()) for p in (base,trial))
    record = b["parent"]
    seed = tomllib.loads((trial/"parent/latest.toml").read_text())
    check(b["args"][0]=="branch" and record["step"]==first and record["file"]==checkpoint(base,first).name and
          b["parent_provenance_sha256"]==file_digest(base/"provenance.json") and
          seed=={k:v for k,v in record.items() if k!="path"} and
          seed["sha256"]==file_digest(checkpoint(base,first))==file_digest(checkpoint(trial/"parent",first)) and
          all(seed[k]==file_digest(base/(k+".toml")) for k in ("config","boundary")),
          "Different branch origin")
    check(a["git"]!=b["git"] and a["julia"]==b["julia"] and a["threads"]==b["threads"] and
          a["patch_sha256"]==b["patch_sha256"]==file_digest(base/"changes.patch")==file_digest(trial/"changes.patch") and
          (base/"changes.patch").stat().st_size==0,"Changed runtime or uncommitted source")
    for name in ("boundary.toml","Manifest.toml"):
        check(file_digest(base/name)==file_digest(trial/name),"Different "+name)
    cfg = [tomllib.loads((p/"config.toml").read_text()) for p in (base,trial)]
    check_enabled(*cfg,"solver","compensated_atomic_lines")
    check(cfg[0]["solver"]["h2_iteration"]=="secant" and cfg[0]["mesh"]["mode"]=="eulerian"
          and cfg[0]["mesh"]["geometry"]=="spherical","Expected fixed spherical grid and H₂ secant")
    verify_same_start(checkpoint(base,first),checkpoint(trial,first),compensated_atomic_lines=True)
    return cfg


def effort(label,pin,states,costs,start,end):
    lo,hi = bracket(states,start)[0],bracket(states,end)[1]
    rows = list(step_rows(label,pin,start,costs))[lo:hi]
    stats = work(label,"cover",states,costs,lo,hi)
    stages = list(records(pin/"h2_stages.csv"))[2*lo:2*hi]
    check(all(c["mode"]=="trbdf2" for c in costs) and len(stages)==2*len(rows),"Expected paired stages")
    for row,budget in zip(rows,list(records(pin/"radiation_budget.csv"))[lo:hi],strict=True):
        check(float(budget["gross_erg"])/float(budget["energy_erg"])==float(row["peak_relative"]),
              "Inconsistent radiation budget")
    worst = max(rows,key=lambda r:float(r["peak_relative"]))
    days = stats["physical_s"]/86400
    return dict(**stats, overrun_s=float(time(states[hi])-end), gmres_day=stats["gmres"]/days,
                average_h2_erg_s=stats["escape_erg"]/stats["physical_s"],
                retained_solves=sum(r["retained_solves"] for r in rows),
                repeats_min=sum(r["held_repeats_min"] for r in rows),
                max_h2_defect=max(float(s[f]) for s in stages for f in ("thermal","relative")),
                rad_abs_erg=fsum(float(r["absolute_rad_erg"]) for r in rows),
                median_peak=median(float(r["peak_relative"]) for r in rows),
                peak=worst["peak_relative"],peak_step=worst["step"],
                peak_shell=worst["peak_shell"],peak_group=worst["peak_group"],
                optical_peak_count=sum(r["peak_group"]=="2" for r in rows))


def extract(path,label,pin,cfg,states,indices):
    pinned_provenance(path,pin/"prefix.sha256",{step(states[i]) for i in indices})
    for i in sorted(indices):
        row = states[i]
        header,t,x = read(checkpoint(path,step(row)),precise=True)
        check(checkpoint_config(header)==cfg and t==clock(row) and x["r"][0]==0 and
              x["T"][0]==float(row["T_c"]),"Mismatched checkpoint")
        for j,m in enumerate(enclosed_mass(x)):
            yield dict(run=label,step=step(row),time_s=t[0],time_lo_s=t[1],shell=j+1,
                       r_cm=x["r"][j+1],mass_msun=float(m),T=x["T"][j],rho=x["rho"][j],
                       u_outer=x["u"][j+1],x_chem_2=x["x_chem_2"][j])


def profiles(samples,label,states,indices,grid):
    result = {}
    for i in sorted(indices):
        r = states[i]
        shells = []
        n = int(float(r["nz"]))
        check(n>0 and (len(grid)==1 or n==len(grid)-1),"Changed shell count")
        for j in range(1,n+1):
            s = next(samples,None)
            check(s is not None and s["run"]==label and step(s)==step(r) and clock(s)==clock(r) and
                  int(s["shell"])==j,"Incorrect sample order or clock")
            cell = {k:float(v) for k,v in s.items() if k!="run"}
            check(all(map(isfinite,cell.values())) and cell["r_cm"]>grid[j-1] and
                  grid.setdefault(j,cell["r_cm"])==cell["r_cm"],"Changed mesh or invalid sample")
            shells.append(cell)
        check(shells[0]["T"]==float(r["T_c"]) and len(shells)==len(grid)-1,"Invalid profile")
        result[i] = shells
    return result


def differences(reference,left,right,weight,face):
    """Peak-normalized sup differences. Report the whole endpoint span in the same norm."""
    for key in ("T","rho","u_outer","x_chem_2","mass_msun"):
        cells = list(zip(reference,left,right,strict=True))
        if key=="mass_msun":
            cells = [cells[face-2]]  # one-based face 1 is the origin
        scale = max(abs(a[key]) for a,b,c in cells)
        check(scale>0,"Undefined relative scale")
        errors = []
        for a,b,c in cells:
            span = c[key]-b[key]
            est = b[key]+float(weight)*span
            errors.append((abs(est-a[key]),abs(span),a,est))
        diff,_,a,est = max(errors,key=lambda x:x[0])
        yield dict(field=key,shell=int(a["shell"]),r_cm=a["r_cm"],base=a[key],estimate=est,
                   sup=diff/scale,bracket_span=max(e[1] for e in errors)/scale)


def report(base,trial,out,anchors,*,through=None,sources=None,samples=None):
    pins = [base,trial]
    (a,ca),(b,cb) = map(history,pins)
    start = step(b[0])-step(a[0])
    stop = len(a)-1 if through is None else through-step(a[0])
    check(0<=start<stop<len(a),"Invalid coverage interval")
    end = time(a[stop])
    origin = time(b[0])
    check(time(a[start])==origin and time(a[start+1])==time(b[1]) and end<=time(b[-1]),
          "Need a common first step and coverage through the baseline endpoint")
    face = int(float(b[0]["j_surface"]))
    check(face>1 and face==float(a[start]["j_surface"]),"Invalid initial surface")
    wanted = {step(a[start+1]),step(a[stop]),*anchors}
    selected = {i:bracket(b,time(r)) for i,r in enumerate(a) if start<i<=stop and step(r) in wanted}
    check(len(selected)==len(wanted),"Requested baseline checkpoint outside the overlap")
    sets = [set(selected),{j for l,h,w in selected.values() for j in (l,h)}]
    labels = ["base","trial"]
    if sources:
        configs = verify_join(*sources,step(b[0]))
        table = [r for args in zip(sources,labels,pins,configs,[a,b],sets,strict=True)
                 for r in extract(*args)]
    else:
        table = list(records(samples))
    grid = {0:0.}
    rows = iter(table)
    x,y = (profiles(rows,*args,grid) for args in zip(labels,[a,b],sets,strict=True))
    check(next(rows,None) is None,"Unexpected profile samples")
    checks = []
    for i,(l,h,w) in selected.items():
        common = dict(step=step(a[i]),elapsed_s=float(time(a[i])-origin),left=step(b[l]),right=step(b[h]),
                      weight=float(w),width_s=float(time(b[h])-time(b[l])),
                      base_face=a[i]["j_surface"],left_face=b[l]["j_surface"],right_face=b[h]["j_surface"])
        for r in differences(x[i],y[l],y[h],w,face):
            checks.append(dict(**common,**r))
        lhs,lo,hi = (float(r["h2_escape"]) for r in (a[i],b[l],b[h]))
        est = lo+float(w)*(hi-lo)
        checks.append(dict(**common,field="h2_escape",shell="",r_cm="",base=lhs,estimate=est,
                           sup=abs(est-lhs)/abs(lhs),bracket_span=abs(hi-lo)/abs(lhs)))
    out.mkdir()
    save(out/"profiles.csv",checks)
    save(out/"samples.csv",table)
    save(out/"cost.csv",[effort(k,p,s,c,origin,end)
                         for k,p,s,c in zip(labels,pins,[a,b],[ca,cb],strict=True)])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("base","trial","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("anchors",type=int,nargs="*")
    parser.add_argument("--through",type=int,help="Last baseline step, defaults to the end of the pin")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--sources",type=Path,nargs=2)
    group.add_argument("--samples",type=Path)
    report(**vars(parser.parse_args()))
