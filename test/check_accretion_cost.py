"""Independent 101-shell start, Run 98 parent and Run 99 precision branch."""
import json
from math import pi
from pathlib import Path
import shutil
import sys
import tomllib

from check_precision_branch import FIRST, REVISION, join
from cloud_centre import M_SUN
from cloud_common_time import bracket, history, required, sample, time, work
from cloud_prefix import INPUTS, file_digest, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, compare
from compare_projection_window import save

YEAR = 31557600


def histories(root):
    return {name:history(root/name/"pin") for name in ("start","parent","branch")}


def capture(root,start,parent,branch):
    dest = root/"data"
    dest.mkdir()
    for name,pin in zip(("start","parent","branch"),("pin","early","branch"),strict=True):
        out = dest/name/"pin"
        out.mkdir(parents=True)
        for file in ("prefix.sha256","solver.csv","diagnostics.csv","conservation.csv","h2_stages.csv"):
            shutil.copyfile(root/pin/file,out/file)
    h = histories(dest)
    targets = (time(h["branch"][0][0]),time(h["start"][0][-1]))
    for name,source,extra in (("start",start,{0,*range(1021,1025)}),
                              ("parent",parent,{0,FIRST}),("branch",branch,{FIRST})):
        steps = extra if name=="parent" else extra|required(h[name][0],targets)
        out = dest/name
        (out/"ck").mkdir()
        for key in INPUTS:
            shutil.copyfile(source/key,out/key)
        for k in steps:
            shutil.copyfile(checkpoint(source,k),checkpoint(out,k))
        pinned_provenance(out,out/"pin/prefix.sha256",steps)


def verify(root):
    a,p,b = (root/k for k in ("start","parent","branch"))
    join(p,b)
    meta = []
    for run,steps in ((a,[0,*range(1021,1025)]),(p,[0,FIRST]),(b,[FIRST])):
        pinned_provenance(run,run/"pin/prefix.sha256",steps)
        meta.append(json.loads((run/"provenance.json").read_text()))
    check(meta[0]["git"]==meta[2]["git"]==REVISION and meta[0]["files"]==meta[2]["files"]
          and meta[0]["args"][:2]==meta[1]["args"][:2]==["run","z19"],"Different solver")
    for key in ("config.toml","Manifest.toml","boundary.toml"):
        check(file_digest(a/key)==file_digest(b/key),"Changed input")
    _,t,x = read(checkpoint(a,0),precise=True)
    _,u,y = read(checkpoint(p,0),precise=True)
    check(t==u==(0.,0.) and not any(x.pop("rho_lo")) and not any(x.pop("radiation_lo"))
          and x==y,"Different initial profiles")
    return x["r"]


def report(root,out):
    grid = verify(root)
    h = histories(root)
    origin = time(h["branch"][0][0])
    end = time(h["start"][0][-1])
    check(origin==time(h["parent"][0][-1])<end,"Wrong parent age")
    out.mkdir()
    events,effort,clocks,shells,accretion,balance = [],[],[],[],[],[]
    for name in ("parent","start"):
        states,costs = h[name]
        for key in (10,14,18,20,"surface",21,22,22.5,22.7):
            field,level = ("has_protostar",1) if key=="surface" else ("logn_c",key)
            i = next(i for i,s in enumerate(states) if float(s[field])>=level)
            r = states[i]
            events.append(dict(run=name,threshold=key,step=i,from_join_s=float(time(r)-origin),
                               bracket_s=r["dt_s"],T_c=r["T_c"],logn_c=r["logn_c"]))
            if key==22:
                split = i
        last = bracket(states,origin)[1]
        effort.extend((work(name,"to22",states,costs,0,split),
                       work(name,"to_join",states,costs,split,last)))
    for name in ("branch","start"):
        states,costs = h[name]
        # Work covering the common period, including each partial edge step in full.
        lo,hi = bracket(states,origin)[0],bracket(states,end)[1]
        effort.append(work(name,"overlap",states,costs,lo,hi))
        profiles = []
        masses = []
        for tag,target in (("begin",origin),("end",end)):
            row,profile,mass = sample(root/name,states,target,grid)
            clocks.append(dict(run=name,when=tag,from_join_s=float(target-origin),**row))
            shells.extend(dict(run=name,when=tag,**s) for s in profile)
            profiles.append(profile)
            masses.append(mass)
        for a,b,m0,m1 in zip(*profiles,*masses,strict=True):
            delta = float(m1-m0)
            accretion.append(dict(run=name,shell=a["shell"],r_cm=a["r_cm"],change_msun=delta,
                                  mdot_msun_yr=delta*YEAR/float(end-origin),
                                  edge_span_msun=a["mass_span_msun"]+b["mass_span_msun"]))
        bc = tomllib.loads((root/name/"boundary.toml").read_text())
        check(bc["inner_kind"]=="wall" and bc["outer_kind"]=="inflow","Unexpected boundaries")
        expected = -4*pi*grid[-1]**2*bc["rho_outer"]*bc["u_outer"]*float(end-origin)/M_SUN
        gain = float(masses[1][-1]-masses[0][-1])
        balance.append(dict(run=name,gain_msun=gain,inflow_msun=expected,
                            fractional_error=(gain-expected)/expected))
    for k,data in (("events",events),("cost",effort),("common",clocks),("profiles",shells),
                   ("accretion",accretion),("balance",balance)):
        save(out/(k+".csv"),data)


def timings(root,out):
    from check_hot_transfer import operators, profile_counts
    from check_cloud_error import coordinate, estimate
    from compare_projection_window import records
    import subprocess

    save(out/"operators.csv",operators(root/"final",{1024:root/"start",1059:root/"branch"}))
    costs = history(root/"start/pin")[1]
    peaks = list(records(root/"peaks.csv"))
    expected = {"T","rho","u","w","x","y","E",*(f"E{i}" for i in range(1,7))}
    initial = read(checkpoint(root/"start",1021),precise=True)[2]
    for k in range(1022,1025):
        endpoint = read(checkpoint(root/"start",k),precise=True)[2]
        stages = [r for r in peaks if int(r["step"])==k]
        check(len(stages)==len(expected) and {r["family"] for r in stages}==expected
              and max(float(r["value"]) for r in stages)==float(costs[k-1]["error_estimate"]),
              "Incomplete or changed time error")
        for r in stages:
            estimate(r)
            state = r
            if r["family"].startswith("E"):
                check(r["family"] in ("E","E"+r["component"]),"Wrong radiation group")
                state = dict(r,family="E")
            check(float(r["emax"])==float(costs[k-1]["error_estimate"])
                  and r["dt"]==costs[k-1]["dt_s"]
                  and float(r["before"])==coordinate(state,initial)
                  and float(r["after"])==coordinate(state,endpoint),"Wrong error endpoints")
        initial = endpoint
    check(len(peaks)==3*len(expected),"Extra time-error samples")
    save(out/"peaks.csv",peaks)
    runs = []
    for name in ("reference","candidate"):
        folder = root/name
        for k,row in zip(range(1022,1025),records(folder/"cost.csv"),strict=True):
            s = costs[k-1]
            check(row["exact"]=="true" and row["warmup"]==str(k==1022).lower()
                  and all(s[j]==row[j] for j in ("step","dt_s","newton","gmres"))
                  and int(row["transfers"])==int(s["h2_transfers"])+int(k==1022)
                  and int(row["reuses"])==int(s["h2_reuses"])-int(k==1022),
                  "Unexpected solver or cache decisions")
            subprocess.run(["h5diff","-q",checkpoint(root/"start",k),folder/f"trial-{k}.h5"],check=True)
            runs.append(dict(method=name,**row))
    save(out/"steps.csv",runs)
    # The _leg! dispatch sites in the pinned d8a19c71 reference are one
    # line below the corresponding sites in the Run 98 solver.
    folder = root/"checkout"
    samples = []
    for k,row in zip(range(1022,1025),records(folder/"cost.csv"),strict=True):
        check(all(row[key]==costs[k-1][key] for key in ("step","dt_s","newton","gmres")),
              "Unexpected profile trajectory")
        if k>1022:
            counts = profile_counts(folder/f"{k}-flat.txt",leg_lines=("153","155"))
            samples.append(dict(**row,**{key+"_samples":v for key,v in counts.items()}))
    save(out/"samples.csv",samples)
    images = []
    for name in ("checkout","archive"):
        image, = records(root/name/"image.csv")
        images.append(dict(project=name,**image))
    save(out/"images.csv",images)
    original = checkpoint(root/"start",1022)
    failure = root/"archive/diverged-1022.h5"
    changes = list(compare(original,failure))
    save(out/"divergence.csv",changes)
    for group in ("/meta","/controller","/state/ir_history"):
        subprocess.run(["h5diff","-q",original,failure,group,group],check=True)
    x,y = (read(p,precise=True)[2] for p in (original,failure))
    keys = {key for key in x if x[key]!=y[key]}
    check(all(key in ("rho_lo","E","F","ir_lo","radiation_lo") or key.startswith(("E_","F_"))
              for key in keys) and {"rho_lo","E","F","radiation_lo"}<=keys,
          "Unexpected changes in the archived-source replay")


if __name__=="__main__":
    if sys.argv[1]=="capture":
        capture(*map(Path,sys.argv[2:]))
    else:
        root,out = map(Path,sys.argv[1:])
        report(root,out)
        timings(root,out)
