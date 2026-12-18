"""Compare Run 98 at the same physical times with and without stored remainders."""
import math
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from check_hot_proposal import targets
from check_hot_recovery import audit, reference
from check_thermal_grid import lw_history, profiles
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume, verify_same_start
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def radiation(steps,folder):
    """Check the denominator of each recorded peak against shell volume and energy."""
    for row,r in zip(steps,records(folder/"radiation.csv"),strict=True):
        step=row["step"]
        _,_,state=read(folder/f"trial-{step}.h5")
        k=int(r["shell"])-1
        check(r["step"]==step and 0<=k<len(state["rho"]) and 1<=int(r["group"])<=6,
              "Wrong radiation budget indices")
        volume=shell_volume(*state["r"][k:k+2])
        energy=volume*math.fsum(state[f"E_{g}"][k] for g in range(1,7))
        stored,gross=float(r["energy_erg"]),float(r["gross_erg"])
        # Both use the high parts. Allow one ulp per addition and the
        # final product to cover the native six-term sequential sum.
        check(abs(energy-stored)<=7*math.ulp(energy) and 0<stored<math.inf and
              0<=gross<=float(r["absolute_erg"]) and gross/stored==float(r["relative"]),
              "Inconsistent radiation budget")
        yield dict(path=folder.name,**r)


def check_control(root,folder,steps,original):
    for s,r in zip(steps,original,strict=True):
        k=int(r["step"])
        subprocess.run(["h5diff","-q",checkpoint(root,k),folder/f"trial-{k}.h5"],check=True)
        check(all(s[key]==r[key] for key in ("step","gmres","rejected_newton","rejected_error","dt_s"))
              and s["err_est"]==r["error_estimate"] and s["accepted_newton"]==r["newton"],
              "Control decisions changed")


def interval(root,window):
    first,last,n=window
    prev,step,_=reference(root,window=window)
    pin=root/"pin"
    clock=stamp(next(iter(records(pin/"diagnostics.csv"))),"time")
    original=reference_window(pin,first,last,slice_clock=clock)[n-first:n-first+2]
    check(step==original[0] and original[0]["dt_s"]==original[1]["dt_s"],"Missing half step")
    return prev,original,2*float(step["dt_s"])


def parent(data,root,window):
    prev,original,dt=interval(root,window)
    n=window[2]
    name=f"parent{n+1}"
    folder=data/name/"control"
    steps,_=trajectory(root,folder,n,prev,original,targets=targets(stamp(prev,"time"),dt,2))
    check_control(root,folder,steps,original)
    row=summary(name,steps)
    del row["wall_s"]
    return row


def verify(data,out,label,root,window):
    n=window[2]
    prev,original,dt=interval(root,window)
    case=data/label
    initial=case/"initial.h5"
    verify_same_start(checkpoint(root,n),initial,compensated_exchange=True)
    out.mkdir()
    work=[]
    budgets=[]
    doses=[]
    paths={}
    for name in ("2","1","4","control"):
        control=name=="control"
        parts=2 if control else int(name)
        grid=targets(stamp(prev,"time"),dt,parts)
        folder=case/name
        steps,end=trajectory(root,folder,n,prev,original,targets=grid,
                             anchor=None if control else initial)
        if control:
            check_control(root,folder,steps,original)
        elif parts==2:
            # Reload the first half with an empty Newton and line workspace.
            half=folder/f"trial-{n+1}.h5"
            restarted,final=trajectory(root,case/"restart",n+1,steps[0],original[1:],
                                       anchor=half,targets=grid[1:])
            check(len(restarted)==len(steps)-1,"Restart changed the number of steps")
            for r in restarted:
                file=f"trial-{r['step']}.h5"
                subprocess.run(["h5diff","-q",folder/file,case/"restart"/file],check=True)
            check(final.name==end.name,"Restart missed the endpoint")
        row=summary(name,steps)
        budgets.extend(radiation(steps,folder))
        doses.extend(lw_history(root,name,steps,folder,
                                start=checkpoint(root,n) if control else initial))
        del row["wall_s"]
        check(row["duration_s"]==dt,"Different elapsed times")
        work.append(dict(row,thermal_trials=sum(int(r["thermal_trials"]) for r in steps),
                         thermal_accepted=sum(int(r["thermal_accepted"]) for r in steps)))
        paths[name]=end
    save(out/"work.csv",work)
    save(out/"radiation.csv",budgets)
    save(out/"exposure.csv",doses)
    pairs=[("control","2"),("control","1"),("1","2"),("2","4")]
    save(out/"profiles.csv",(dict(reference=x,trial=y,**r) for x,y in pairs
                             for r in profiles(paths[x],paths[y],compensated_exchange=x=="control")))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    controls=sys.argv[1:2]==["--controls"]
    data,out=map(Path,sys.argv[2:] if controls else sys.argv[1:])
    out.mkdir()
    late=(700,709,706)
    early=(660,668,665)
    if controls:
        save(out/"recovery.csv",audit(data,source="cloud",window=late))
        save(out/"work.csv",[parent(data,data/"retry",early),parent(data,data/"cloud",late)])
    else:
        verify(data,out/"late","late",data/"cloud",late)
        verify(data,out/"early","early",data/"retry",early)
