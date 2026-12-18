"""Compare two continuous fixed-grid clouds at first central density crossings.

Capture selected checkpoints and complete ledgers from each run into a fresh
directory. The comparison also works from those archives alone. Interpolation
operates only on diagnostics, never on a state used for continuation.
"""
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
import tomllib

from cloud_chemistry import M_H
from cloud_dissociation import H_LEVELS, dissociation_constant, partition, read_eos, read_states
from cloud_line_budget import budgets, summary
from cloud_prefix import INPUTS, STAGES, file_digest, history, valid_advance
from cloud_slice import select_frames
from compare_cloud_states import checkpoint_config, read
from compare_projection_window import records, save
from force_window import saved_frames
from refinement_cost import stamp


def check(condition,message):
    if not condition:
        raise ValueError(message)


def difference(after,before):
    """Subtract epochs without losing the small low words."""
    return math.fsum((*after,-before[0],-before[1]))


def interpolate(xs,ys):
    """Value at zero using distinct offsets ordered across one crossing."""
    if not (len(xs)==len(ys) and len(xs) in (2,3) and xs[0]<=0<=xs[-1]
            and all(a<b for a,b in zip(xs,xs[1:])) and all(map(math.isfinite,(*xs,*ys)))):
        raise ValueError("Need a local, increasing bracket")
    return math.fsum(y*math.prod(z/(z-x) for z in xs if z!=x)
                     for x,y in zip(xs,ys,strict=True))


def checkpoint(root,step):
    return root/"ck"/f"ck_{step:09d}.h5"


def density_crossing(rows,config,power):
    """Titan's primordial milestone uses X rho/m_H. logn_c stores log10(rho/m_H)."""
    offset = math.log10(config["microphysics"]["x_primordial"])
    i = next((n for n,r in enumerate(rows) if float(r["logn_c"])+offset>=power),None)
    check(i is not None and i>0,f"Missing 10^{power} density crossing")
    return i


def crossings(rows,fractions,config,last_power):
    """Find brackets, then require the full precision states to confirm them."""
    for power in range(12,last_power+1):
        i = density_crossing(rows,config,power)
        check(i>=2 and i+1<len(rows),f"Incomplete 10^{power} bracket")
        yield f"density_{power}",i,"logn",power
    # First downward crossings after the cloud becomes predominantly
    # molecular. The quarter fraction enters Titan's surface test.
    first = next((i for i,x in enumerate(fractions) if x>.5),len(rows))
    for value in (.5,.25):
        for i in range(first+1,len(rows)):
            if fractions[i]<=value<fractions[i-1]:
                check(fractions[i]!=value and i>=2 and i+1<len(rows),"Ambiguous or incomplete H₂ crossing")
                yield f"xH2_{value}",i,"minus_h2",-value
                break
    for i,r in enumerate(rows):
        if float(r["has_protostar"])==1:
            check(i>0,"Missing surface onset")
            yield "surface",i,None,None
            break


def capture(root,stop,power,out):
    out.mkdir()
    (out/"ck").mkdir()
    for name in (*INPUTS,"changes.patch"):
        shutil.copyfile(root/name,out/name)
    config = tomllib.loads((root/"config.toml").read_text())
    def copy(name,expected):
        data,rows = history(root/name,expected)
        (out/name).write_bytes(data)
        return rows
    diagnostic = copy("diagnostics.csv",((i,None) for i in range(stop+1)))
    for name in ("conservation","radiation_budget","solver"):
        accepted = copy(name+".csv",((i,None) for i in range(1,stop+1)))
    copy("h2_stages.csv",((int(r["step"]),s) for r in accepted for s in STAGES[r["mode"]]))
    fractions = []
    for i,t,f in saved_frames(root,0,stop,precise=True):
        check(i==len(fractions) and stamp(diagnostic[i],"time")==t,"Unpaired frame")
        fractions.append(f["xH2"][0])
    check(len(fractions)==stop+1,"Short fraction history")
    save(out/"central.csv",(dict(step=i,xH2=x) for i,x in enumerate(fractions)))
    steps = {0}
    for name,i,key,_ in crossings(diagnostic,fractions,config,power):
        steps.update(range(i-2,i+2) if key else (i-1,i))
        if name.startswith("density"):
            mark = "primordial_nH_1e"+name.split("_")[1]
        elif not key:
            mark = "protostar_criterion"
        else:
            continue
        check(file_digest(root/"milestones"/(mark+".h5"))==file_digest(checkpoint(root,i)),
              f"Milestone mismatch at {i}")
    for i in sorted(steps):
        shutil.copyfile(checkpoint(root,i),checkpoint(out,i))
    select_frames(root/"export",out/"export",sorted(steps),
                  {i:stamp(diagnostic[i],"time") for i in steps})


def validate_pair(roots):
    base,other = roots
    for name in ("boundary.toml","Manifest.toml"):
        check(file_digest(base/name)==file_digest(other/name),f"Different {name}")
    configs = [tomllib.loads((p/"config.toml").read_text()) for p in roots]
    a,b = configs
    m = a["microphysics"]
    check(m.get("h2_spectrum","dunham")=="dunham" and m["include_h2_ali"] and m["h2_tables_sha256"]
          and m["include_deuterium"] and m["include_nucnet"] and m["kinetics"]=="primordial_coupled"
          and a["mesh"]["mode"]=="eulerian" and a["mesh"]["regular_centre"]
          and a["mesh"]["geometry"]=="spherical","Expected fixed primordial reference")
    check(dict(a,microphysics=dict(m,h2_spectrum="racppk"))==b,"Only H₂ spectrum may change")
    for root,config in zip(roots,configs,strict=True):
        info = json.loads((root/"provenance.json").read_text())
        check(info["args"][:2]==["run","z19"] and not (root/"changes.patch").read_bytes(),
              "Expected an unmodified z=19 start")
        raw,t,_ = read(checkpoint(root,0),precise=True)
        check(t==(0.,0.) and checkpoint_config(raw)==config,"Wrong initial checkpoint")
    for group in ("/meta","/state","/controller"):
        subprocess.run(["h5diff","-q",checkpoint(base,0),checkpoint(other,0),group,group],check=True)
    return configs


def track(root,cfg,power):
    rows = list(records(root/"diagnostics.csv"))
    xs = list(records(root/"central.csv"))
    steps = list(records(root/"solver.csv"))
    energy = list(budgets([root]))
    check(len(rows)==len(xs)==len(steps)+1==len(energy)+1 and stamp(rows[0],"time")==(0.,0.),
          "Ledger length or origin mismatch")
    fractions = []
    for i,(r,x) in enumerate(zip(rows,xs,strict=True)):
        check(i==int(x["step"])==float(r["step"]) and 0<=float(x["xH2"])<=1,"Bad sample")
        if i:
            check(stamp(steps[i-1],"time")==stamp(r,"time") and
                  float(r["dt_s"])==float(steps[i-1]["dt_s"]) and
                  valid_advance(stamp(rows[i-1],"time"),stamp(r,"time"),float(r["dt_s"])),"Bad clock")
        fractions.append(float(x["xH2"]))
    grid = read(checkpoint(root,0),precise=True)[2]["r"]
    @lru_cache(None)
    def sample(i):
        raw,t,s = read(checkpoint(root,i),precise=True)
        rho,T = s["rho"][0],s["T"][0]
        x,hp,hd = (s[f"x_chem_{k}"][0] for k in (2,1,6))
        p,d = s["Y_nuc_1"][0],s["Y_nuc_2"][0]
        logn = math.log10(rho/M_H)
        check(t==stamp(rows[i],"time") and T==float(rows[i]["T_c"]) and
              abs(logn-float(rows[i]["logn_c"]))<=math.ulp(logn) and
              struct.pack("<f",x)==struct.pack("<f",fractions[i]) and
              s["r"]==grid and checkpoint_config(raw)==cfg,f"Wrong checkpoint at step {i}")
        # Use Titan's primordial density marker and separately reconstruct
        # the local H inventory with the elemental abundances at this step.
        n = rho*(p+2*d)/M_H
        # Reproduce the smooth D/H convention in Residuals._doh_from_yp_yd.
        abundance = d/math.sqrt(p*p+1e-120)
        abundance /= math.sqrt(math.sqrt(1+abundance**4))
        H,H2 = n*(1-hp-x-abundance*hd),n*x/2
        check(min(H,H2)>0,"Neutral quotient undefined")
        return dict(step=i,time_s=t[0],time_lo_s=t[1],
                    logn=math.log10(rho*cfg["microphysics"]["x_primordial"]/M_H),
                    T_K=T,xH2=x,xHp=hp,minus_h2=-x,logQ=math.log(H*H/H2),
                    first_face_cm_s=s["u"][1],rho_c=rho)
    events = {name:(key,target,[sample(k) for k in (range(i-2,i+2) if key else (i-1,i))])
              for name,i,key,target in crossings(rows,fractions,cfg,power)}
    git = json.loads((root/"provenance.json").read_text())["git"]
    return events,dict(solver=git,through=steps[-1]["step"],**summary(energy))

def estimates(event,origin):
    key,target,points = event
    if len(points)!=4 or not points[1][key]<target<=points[2][key]:
        raise ValueError("Full precision bracket failed")
    for group in (points[1:3],points[:3],points[1:]):
        xs = [p[key]-target for p in group]
        def value(k):
            return interpolate(xs,[p[k] for p in group])
        times = [difference(stamp(p,"time"),origin) for p in group]
        yield dict(elapsed_s=interpolate(xs,times),
                   **{k:value(k) for k in ("logn","T_K","xH2","xHp","logQ","first_face_cm_s")})


def log_k(T,levels):
    ground = dissociation_constant(T,partition(T,levels))
    return math.log(ground)+2*math.log(partition(T,H_LEVELS)/4)


def contributions(a,b,models):
    """Symmetric two-factor decomposition of the ideal, dilute change in ln K."""
    left,right = models
    t,u = a["T_K"],b["T_K"]
    lt,lu = log_k(t,left),log_k(u,left)
    rt,ru = log_k(t,right),log_k(u,right)
    levels = ((rt-lt)+(ru-lu))/2
    temperature = ((lu-lt)+(ru-rt))/2
    return dict(levels_dlnK=levels,temperature_dlnK=temperature,
                base_lnQ_over_K=a["logQ"]-lt,trial_lnQ_over_K=b["logQ"]-ru,
                residual_dlnQ_over_K=(b["logQ"]-ru)-(a["logQ"]-lt))


def pair(a,b):
    check(a[:2]==b[:2],"Different landmarks")
    lo,hi = (1,2) if a[0] else (0,1)
    def time(event,i):
        return stamp(event[2][i],"time")
    low = difference(time(b,lo),time(a,hi))
    high = difference(time(b,hi),time(a,lo))
    bound = dict(base_step=a[2][hi]["step"],trial_step=b[2][hi]["step"],
                 delay_min_s=low,delay_max_s=high)
    if not a[0]:
        return bound,[]
    rows = []
    origin = time(a,lo)
    for method,l,r in zip(("linear","left","right"),estimates(a,origin),estimates(b,origin),strict=True):
        delay = r["elapsed_s"]-l["elapsed_s"]
        if method=="linear":
            check(low<=delay<=high,"Crossing estimate outside brackets")
        rows.append((dict(method=method,delay_s=delay,**{
            "delta_"+k:r[k]-l[k] for k in l if k!="elapsed_s"}),l,r))
    return bound,rows


def analyze(roots,power,models,out):
    configs = validate_pair(roots)
    runs = [track(root,c,power) for root,c in zip(roots,configs,strict=True)]
    first,second = (r[0] for r in runs)
    check(first.keys()==second.keys(),"Need matching phase coverage in both prefixes")
    brackets,points,phases,thermal = [],[],[],[]
    for name,a in first.items():
        b = second[name]
        bound,rows = pair(a,b)
        brackets.append(dict(event=name,**bound))
        for label,series in zip(("dunham","racppk"),(a,b),strict=True):
            points.extend(dict(event=name,model=label,**p) for p in series[2])
        for diff,left,right in rows:
            phases.append(dict(event=name,**diff,base_T_K=left["T_K"],base_xH2=left["xH2"],
                               base_logn=left["logn"],base_logQ=left["logQ"]))
            thermal.append(dict(event=name,method=diff["method"],**contributions(left,right,models)))
    out.mkdir()
    for name,table in (("brackets",brackets),("samples",points),("phases",phases),
                       ("chemistry",thermal),("energy",[r[1] for r in runs])):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("tables",type=Path)
    parser.add_argument("dunham",type=Path)
    parser.add_argument("--power",type=int,default=20,choices=range(12,24))
    parser.add_argument("--capture",type=Path,nargs=2,metavar=("BASE","TRIAL"))
    parser.add_argument("--stop",type=int)
    args = parser.parse_args()
    roots = [args.directory/name for name in ("dunham","racppk")]
    if bool(args.capture)!=(args.stop is not None):
        parser.error("Specify --capture and --stop together")
    if args.capture:
        check(all(p.resolve() not in args.directory.resolve().parents for p in args.capture),
              "Keep snapshots outside managed runs")
        args.directory.mkdir()
        for source,root in zip(args.capture,roots,strict=True):
            capture(source,args.stop,args.power,root)
    analyze(roots,args.power,(read_eos(args.dunham),read_states(args.tables)),args.output)
