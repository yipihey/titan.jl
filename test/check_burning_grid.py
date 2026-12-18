"""Compare ABN02 step 2637 trials only at coincident two-part clocks."""
from collections import defaultdict
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from cloud_boundary_work import records
from cloud_ledger_balance import consistent, rows
from cloud_prefix import attributes, clock_after, file_digest
from cloud_spectrum import check
from compare_cloud_states import checkpoint_config, differences, read
from compare_projection_window import save

MODES = ("native","paired","gravity","combined")
LEVELS = (1,2,4,8)
FINER = (16,32)
GRADED = ("bounded","allfaces")
JOINT = ("balanced","refined","guard","guardfine")
TYPED = ("joint","joint_restored")
COMPATIBLE = ("gravity","finer",*GRADED,*JOINT)


def inspect(path,mode):
    fixture = Path(__file__).resolve().parent/"fixtures/abn02/deuterium.h5"
    check(file_digest(fixture)=="92f5a66ccb35828495fb4846425a83f4ade95fda2dcfc6b7482c83878c37eabb",
          "Changed deuterium fixture")
    t0,span = map(float,attributes(fixture,"/meta/time","/meta/dt_next"))
    start = t0,0.
    steps = list(records(path/mode/"steps.csv"))
    stages = iter(rows(path/f"{mode}.csv"))
    faces = iter(rows(path/f"{mode}-faces.csv"))
    energy = iter(rows(path/mode/"energy.csv"))
    config = None
    endpoints = {}
    totals,spatial = [],[]
    detail = []
    levels = LEVELS+FINER if mode in GRADED else FINER if mode in ("finer","refined","guardfine") else LEVELS
    if mode in TYPED:
        levels = (8,16,32)
    for n in levels:
        sequence = [r for r in steps if int(r["n"])==n]
        check(sequence,"Empty replay")
        grid = defaultdict(list)
        history = defaultdict(list)
        clock = start
        goal = 1
        for i,r in enumerate(sequence,1):
            s,e = next(stages),next(energy)
            dt = float(r["dt_used"])
            check(int(r["i"])==i and int(r["goal"])==goal and s["n"]==e["n"]==n and
                  s["i"]==e["i"]==i and r["ok"]=="true" and r["mode"]=="trbdf2"
                  and 0<dt==s["dt"]<=float(r["dt_cap"]),"Unmatched accepted step")
            check(e["dE_tot"]+e["flux_work"]-e["src_net"]==s["imbalance"]==e["imbalance"] and
                  s["src_net"]==e["src_net"] and s["dp"]>0,"Broken ledger")
            statefile = path/mode/str(n)/f"end-{i}.h5"
            cfg,t,state = read(statefile,precise=True,include_h2=False)
            config = cfg if config is None else config
            check(cfg==config and min(state["T"])>0 and min(state["rho"])>0 and
                  min(state["Y_nuc"])>=0 and state["T"][0]==s["centre_K"]
                  and state["Y_nuc_2"][0]==s["D_c"] and state["Y_nuc_3"][0]==s["Y3_c"],
                  "Unexpected path or state")
            layer = []
            for j in range(2,len(state["r"])):
                face = next(faces)
                check((face["n"],face["i"],face["j"],face["r_cm"])==(n,i,j,state["r"][j-1]),
                      "Mismatched gravity face")
                history[j].append(face)
                layer.append(face)
            for key in ("work","transport"):
                consistent(fsum(f[key] for f in layer),s[key],fsum(abs(f[key]) for f in layer),len(layer))
            check(all(f["dp_outer"]==g["dp_inner"] for f,g in zip(layer,layer[1:])),"Broken shell order")
            consistent(fsum([layer[0]["dp_inner"]]+[f["dp_outer"] for f in layer]),s["dp"],s["dp"],len(layer)+1)
            target = clock_after(start,span*(goal/n))
            check(clock_after(clock,dt)==t<=target,"Unexpected clock")
            clock = t
            goal += int(clock==target)
            controller = float(r["err_est"])
            check(isfinite(controller) and controller>=0,"Invalid error estimate")
            if mode in ("native",*COMPATIBLE,"joint"):
                check(s["original_error"]==controller and s["ordinary_imbalance"]==s["imbalance"],
                      "Unmodified control did not reproduce")
            # The two D counts use different operation orders for
            # two channels, two stages and the 100 shells.
            check(abs(s["D_destroyed"]+s["D_reactions"])<=400*ulp(s["D_destroyed"]),
                  "D consumed disagrees with heating channels")
            detail.append(dict(mode=mode,n=n,i=i,goal=int(r["goal"]),time_s=t[0],time_lo_s=t[1],
                               error=controller,ordinary=s["original_error"],dt=dt,
                               **{key:s[key] for key in ("shifted","shell","group","rad_error","weight",
                                  "core","shifted_shell","shifted_group","shifted_rad","shifted_weight")}))
            for k,v in s.items():
                grid[k].append(v)
            grid["controller_delta"].append(abs(controller-s["original_error"]))
            grid["prediction_gap"].append(abs(controller-s["shifted" if mode=="paired" else "original_error"]))
        check(goal==n+1 and clock==clock_after(start,span),"Incomplete interval")
        endpoints[n] = clock,state
        for j,series in history.items():
            summed = {key:fsum(r[key] for r in series) for key in ("work","transport","dp_inner","dp_outer","negative")}
            outside = max(r["outside"] for r in series)
            if mode in (*GRADED,*JOINT,*TYPED):
                check(outside==0,"D reconstruction outside adjacent states")
            spatial.append(dict(mode=mode,n=n,face=j,r_cm=state["r"][j-1],
                                outside=outside,min_D=min(min(r["D_tr"],r["D_bdf"]) for r in series),
                                gap=summed["work"]+summed["transport"],**summed))
        ref = spatial[-len(history):]
        totals.append(dict(mode=mode,n=n,steps=len(sequence),start=start[0],start_lo=start[1],span=span,
            end=clock[0],end_lo=clock[1],gmres=sum(int(r["gmres"]) for r in sequence),
            retries=sum(int(r["retry"])+int(r["error_retry"]) for r in sequence),
            centre_K=s["centre_K"],D_c=s["D_c"],Y3_c=s["Y3_c"],peak_dY=max(grid["max_dY"]),
            error_delta=max(grid["controller_delta"]),prediction_gap=max(grid["prediction_gap"]),
            **{key:fsum(grid[key]) for key in ("dp","pp","nuclear","src_net","D_reactions","D_destroyed",
                "D_in","D_stored","D_gap","mass_gap","imbalance","ordinary_imbalance","dU","work",
                "uncancelled","boundary","remaining","dp_peak","He3_gap","H_gap","transport","temporal",
                "potential_gap")},
            min_shell=int(min(grid["k"])),max_shell=int(max(grid["k"])),
            negative=fsum(r["negative"] for r in ref),min_D=min(r["min_D"] for r in ref),
            outside=max(r["outside"] for r in ref),
            absolute=fsum(map(abs,grid["imbalance"])),D_abs=fsum(map(abs,grid["D_gap"]))))
    check(len(steps)==len(detail) and next(stages,None) is None and next(energy,None) is None
          and next(faces,None) is None,
          "Unexpected rows")
    settings = checkpoint_config(config)
    check(settings["hydro"].pop("compatible_gravity_work",False)==(mode in ("combined",*COMPATIBLE,*TYPED)),
          "Wrong gravity work mode")
    if mode in TYPED:
        check(settings["hydro"]["balanced_isotope_flux"] and settings["solver"]["isotope_projection"] == "underflow",
              "Wrong isotope controls")
    return totals,detail,settings,endpoints,spatial


def trace(path,mode):
    """Find which accepted isotope equations carry the measured discrepancy."""
    check(mode in ("gravity","balanced",*GRADED),"Unknown tracer mode")
    record = iter(rows(path/f"{mode}-rows.csv"))
    faces = iter(r for r in rows(path/f"{mode}-faces.csv") if r["n"]==8)
    for step in rows(path/f"{mode}.csv"):
        if step["n"]!=8:
            continue
        i = int(step["i"])
        current = [next(faces) for _ in range(99)]
        for stage,key in ((1,"D_tr"),(2,"D_bdf")):
            shell = [next(record) for _ in range(100)]
            check(all((r["n"],r["i"],r["stage"],r["k"])==(8,i,stage,k)
                      for k,r in enumerate(shell,1)),"Wrong D row order")
            peak = max(shell,key=lambda r:abs(r["residual"]))
            negative = min(current,key=lambda r:r[key])
            check(all(f["r_cm"]==r["r_cm"] and f["j"]==r["k"]+1
                      for r,f in zip(shell[:-1],current,strict=True)),"Different face labels")
            # Match the peak receiving shell to the adjacent outer face.
            # Rounding in the storage products can separate the raw row
            # sum from the wide inventory. Retain the signed difference.
            yield dict(mode=mode,i=i,stage=stage,total=fsum(r["residual"] for r in shell),
                       absolute=fsum(abs(r["residual"]) for r in shell),k=int(peak["k"]),
                       peak=peak["residual"],old=peak["old"],Y=peak["Y"],reaction=peak["reaction"],
                       delta_Y=peak["delta_Y"],face=int(negative["j"]),min_D=negative[key],
                       at27=shell[26]["residual"],D_face28=current[26][key],
                       step_gap=step["D_gap"] if stage==2 else None)
    check(next(record,None) is None and next(faces,None) is None,"Unexpected D rows")



def analyze(path,out):
    totals,detail,gaps,spatial = [],[],[],[]
    cases = {}
    for mode in (*MODES,"finer",*GRADED):
        budget,records_,settings,states,faces = inspect(path,mode)
        spatial.extend(faces)
        if not cases:
            original = settings
        check(settings==original,"Unmatched configurations")
        cases[mode] = states
        totals.extend(budget)
        detail.extend(records_)
    check(len({(r["start"],r["start_lo"],r["span"]) for r in totals})==1,"Mismatched windows")

    def diff(left,right,na,nb):
        ta,a = cases[left][na]
        tb,b = cases[right][nb]
        check(ta==tb and a["r"]==b["r"] and a.keys()==b.keys(),"Incompatible endpoints")
        for k in a:
            gaps.append(dict(left=left,right=right,na=na,nb=nb,**differences(ta[0],k,a[k],b[k])))
    for n in LEVELS:
        for left,right in (("native","paired"),("gravity","combined"),("native","gravity")):
            diff(left,right,n,n)
        if n>1:
            for mode in MODES:
                diff(mode,mode,n//2,n)
    diff("gravity","finer",8,16)
    diff("finer","finer",16,32)
    for n in LEVELS+FINER:
        for mode in GRADED:
            diff("finer" if n in FINER else "gravity",mode,n,n)
            if n>1:
                diff(mode,mode,n//2,n)
    out.mkdir()
    save(out/"trace.csv",(r for m in ("gravity",*GRADED) for r in trace(path,m)))
    for name,data in (("totals",totals),("controller",detail),("profiles",gaps),("faces",spatial)):
        save(out/(name+".csv"),data)


if __name__=="__main__":
    analyze(*map(Path,sys.argv[1:]))
