"""Measure isotope residuals and accepted-state differences during D burning."""
from itertools import groupby
from math import fsum
from pathlib import Path
import subprocess
import sys

from check_balanced_faces import compare_transport, records
from check_burning_grid import TYPED
from cloud_ledger_balance import rows
from cloud_prefix import attributes, clock_after
from cloud_spectrum import check
from compare_cloud_states import read, differences
from compare_projection_window import save


def pairs():
    for n in (8,16,32):
        yield (*TYPED,n,n)
        if n > 8:
            for mode in TYPED:
                yield (mode,mode,n//2,n)


def shell_residuals(root, mode, trial):
    n, steps = trial["n"], trial["steps"]
    path = root/"local"/f"{mode}-{n}.csv"
    stages = [s for s in rows(root/f"{mode}.csv") if s["n"]==n]
    groups = groupby(rows(path), lambda s: (int(s["i"]),int(s["stage"]),int(s["j"])))
    expected = [(i,t,j) for i in range(1,steps+1) for t in (1,2) for j in (2,3)]
    for key, (observed, data) in zip(expected, groups, strict=True):
        i,t,j = key
        shell = list(data)
        check(key==observed and [(s["n"],s["k"]) for s in shell]==[(n,k) for k in range(1,101)],
              "Unexpected residual order")
        check(all(s["mass"]>0 and s["Y"]>=0 and s["T"]>0 for s in shell), "Invalid stage")
        if t==2:
            check(shell[0]["Y"]==stages[i-1]["D_c" if j==2 else "Y3_c"], "Changed central abundance")
        largest = max(shell, key=lambda s:abs(s["residual"]))
        yield dict(mode=mode,n=n,i=i,stage=t,j=j,k=int(largest["k"]),Y=largest["Y"],
                   reaction=fsum(s["reaction"] for s in shell), peak=largest["residual"],
                   signed=fsum(s["residual"] for s in shell),
                   gross=fsum(abs(s["residual"]) for s in shell))


def budget(root, mode, trial, stages, local):
    n = trial["n"]
    costs = [r for r in rows(root/mode/"cost.csv") if r["n"]==n]
    check([r["i"] for r in costs]==[s["i"] for s in stages]==list(range(1,trial["steps"]+1)),
          "Unexpected cost records")
    D = [r for r in local if r["j"]==2]
    he = [r for r in local if r["j"]==3]
    destroyed = trial["D_destroyed"]
    check(destroyed>0 and len(D)==len(he)==2*trial["steps"], "Missing D or He3 rows")
    def total(series, field):
        return fsum(s[field] for s in series)
    # The reaction source from the residual workspace and the
    # inventory probe use different orders of multiplication and sum.
    # Report the absolute discrepancy before cancellation over time.
    reaction_gap = fsum(abs(fsum((a["reaction"],b["reaction"],-s["D_reactions"])))
                        for a,b,s in zip(D[::2],D[1::2],stages,strict=True))
    return dict(mode=mode,n=n,accepted=trial["steps"],seconds=trial["span"],gmres=trial["gmres"],
                retries=trial["retries"],heat=trial["nuclear"],D_heating=trial["dp"],
                heat_peak_fraction=trial["dp_peak"]/trial["dp"],
                D_in=trial["D_in"],D_stored=trial["D_stored"],D_destroyed=destroyed,
                D_gap=trial["D_gap"],D_abs=trial["D_abs"],D_rows=total(D,"signed"),
                D_gross_rows=total(D,"gross"),D_reaction_gap=reaction_gap,
                He3_gap=trial["He3_gap"],He3_rows=total(he,"signed"),He3_gross_rows=total(he,"gross"),
                mass_gap=trial["mass_gap"],signed=trial["ordinary_imbalance"],
                gross=fsum(abs(s["ordinary_imbalance"]) for s in stages),
                reported=trial["imbalance"],reported_abs=trial["absolute"],
                error_delta=trial["error_delta"],wall_s=total(costs,"wall_s"),
                compile_s=total(costs,"compile_s"),allocated=total(costs,"bytes"),
                peak_rss=max(s["peak_rss_bytes"] for s in costs))


def radial_history(root, mode, trial, history, profiles):
    n = trial["n"]
    initial = trial["start"],trial["start_lo"]
    endpoints = {}
    # Include every advance and remember the last endpoint at each target.
    for s in records(root/mode/"steps.csv"):
        if int(s["n"]) != n:
            continue
        i,goal = int(s["i"]),int(s["goal"])
        path = root/mode/str(n)/f"end-{i}.h5"
        cfg,t,state = read(path,precise=True,include_h2=False)
        endpoints[goal] = cfg,t,state
        elapsed = fsum((*t,-initial[0],-initial[1]))
        history.append(dict(mode=mode,n=n,i=i,goal=goal,elapsed_s=elapsed,dt=float(s["dt_used"]),
                            T1=state["T"][0],T2=state["T"][1],T3=state["T"][2],
                            rho2=state["rho"][1],u2=state["u"][1],u3=state["u"][2]))
    for i in range(1,n+1):
        check(endpoints[i][1]==clock_after(initial,trial["span"]*(i/n)), "Incomplete target")
    state = endpoints[n][2]
    faces = [r for r in rows(root/f"{mode}-faces.csv") if r["n"]==n]
    for k, temp in enumerate(state["T"]):
        side = "dp_outer" if k else "dp_inner"
        heat = fsum(r[side] for r in faces if r["j"]==max(2,k+1))
        profiles.append(dict(mode=mode,n=n,k=k+1,r_cm=state["r"][k+1],T=temp,
                             rho=state["rho"][k],D=state["Y_nuc_2"][k],dp_erg=heat))
    return endpoints


def clocks(n, left, right):
    for i in range(1,n+1):
        ca,ta,a = left[i]
        cb,tb,b = right[i]
        check(ta==tb and ca==cb and a["r"]==b["r"],"Different target state metadata")
        for key in ("T","rho","u","Y_nuc_2","Y_nuc_3","x_chem_2"):
            yield dict(n=n,goal=i,time_lo=ta[1],**differences(ta[0],key,a[key],b[key]))


def restarts(root, mode):
    steps = records(root/mode/"steps.csv")
    for n, row in zip((8,16,32), records(root/f"{mode}-restart.csv"), strict=True):
        last = [s for s in steps if int(s["n"])==n][-1]
        check(row["name"]==mode and
              all(last[key]==row[key] for key in ("n","i","dt_used","err_est","gmres","niters")),
              "Restart changed last-step diagnostics")
        yield row


def estimator(root, mode):
    # Replay both temperature weights on the very same accepted stages.
    # This only predicts rejections, not the solution after retrying.
    states = records(root/f"{mode}-thermal.csv")
    for r, s in zip(states, records(root/mode/"steps.csv"), strict=True):
        a = {key:float(value) for key,value in r.items()}
        check((r["n"],r["i"],r["dt"])==(s["n"],s["i"],s["dt_used"]) and
              a["original_error"]==float(s["err_est"])<=a["limit"] and
              a["raw"]==a["e_T"]/a["wc"]>=a["raw2"]==a["weighted2"]/a["weight2"],
              "Changed temperature estimate")
        mid = root/mode/r["n"]/("tr-"+r["i"]+".h5")
        _,_,state = read(mid,precise=True,include_h2=False)
        check(state["T"][1]==a["stage2"],"Wrong intermediate temperature")
        yield dict(mode=mode,**r,reject_temperature=a["raw"]>a["limit"])


def startup(root):
    """Compare the first 1/32 of the interval with and without the temperature weight."""
    for phase in ("tr","end"):
        file = f"{phase}-1.h5"
        subprocess.run(["h5diff","-q",root/"joint"/"32"/file,root/"first"/"32"/file],check=True)
        # At eight equal steps, the controller histories differ but
        # actual timesteps coincide. Compare the physical datasets.
        for i in range(1,9):
            file = f"{phase}-{i}.h5"
            subprocess.run(["h5diff","-q",root/"first"/"256"/file,root/"temperature"/"256"/file,
                            "/state","/state"],check=True)
    fixture = Path(__file__).resolve().parent/"fixtures/abn02/deuterium.h5"
    _,start,a = read(fixture,precise=True,include_h2=False)
    span = float(attributes(fixture,"/meta/dt_next")[0])
    config = read(root/"joint/32/end-1.h5",precise=True,include_h2=False)[0]
    grids = {"first":(32,128,256), "temperature":(32,128,256),
             "finer_start":(512,1024), "finest_start":(2048,)}
    for mode, levels in grids.items():
        table = records(root/mode/"steps.csv")
        energy = records(root/mode/"energy.csv")
        check(set(int(r["n"]) for r in table)==set(levels) and len(energy)==len(table),"Wrong grids")
        for n in levels:
            t = start
            goal = 1
            steps = [r for r in table if int(r["n"])==n]
            energies = [e for e in energy if int(e["n"])==n]
            for i,(r,e) in enumerate(zip(steps,energies,strict=True),1):
                path = root/mode/str(n)
                c,epoch,state = read(path/f"end-{i}.h5",precise=True,include_h2=False)
                cm,_,mid = read(path/f"tr-{i}.h5",precise=True,include_h2=False)
                dt = float(r["dt_used"])
                target = clock_after(start,span*(goal/n))
                check(c==cm==config and state["r"]==mid["r"]==a["r"] and
                      r["mode"]=="trbdf2" and r["ok"]=="true" and
                      i==int(r["i"])==int(e["i"]) and goal==int(r["goal"]) and
                      state["T"][0]==float(e["T"]) and state["rho"][0]==float(e["rho"]) and
                      float(e["dE_tot"])+float(e["flux_work"])-float(e["src_net"])==float(e["imbalance"]) and
                      0<dt<=float(r["dt_cap"]) and clock_after(t,dt)==epoch<=target,
                      "Unmatched startup")
                t = epoch
                yield dict(mode=mode,n=n,i=i,goal=goal,elapsed=fsum((*t,-start[0],-start[1])),
                           dt=dt,err=r["err_est"],gmres=r["gmres"],retry=r["retry"],
                           error_retry=r["error_retry"],stage2=mid["T"][1],end2=state["T"][1],
                           rho2=state["rho"][1],T29=state["T"][28],D29=state["Y_nuc_2"][28],
                           net_source=float(e["src_net"]),imbalance=float(e["imbalance"]))
                goal += int(t==target)
            check(goal==n//32+1 and t==clock_after(start,span/32),"Missed startup clock")


def refinement(samples):
    # All targets are binary fractions of the same interval. Compare
    # at exact common targets without interpolating between solutions.
    cases = {key:list(group) for key,group in groupby(samples,lambda r:(r["mode"],r["n"]))}
    reference = cases["finest_start",2048]
    ref = {s["goal"]:s for s in reference}
    for (mode,n),series in cases.items():
        endpoints = {s["goal"]:s for s in series}
        aligned = [(r,ref[i*(2048//n)]) for i,r in endpoints.items()]
        check(all(r["elapsed"]==s["elapsed"] for r,s in aligned),"Noncoincident comparison")
        end,finest = aligned[-1]
        yield dict(mode=mode,n=n,targets=n//32,accepted=len(series),
                   retries=sum(int(r["retry"])+int(r["error_retry"]) for r in series),
                   gmres=sum(int(r["gmres"]) for r in series),first_dt=series[0]["dt"],
                   T2=end["end2"],T2_delta=end["end2"]-finest["end2"],
                   T2_peak_difference=max(abs(r["end2"]-s["end2"]) for r,s in aligned),
                   T29=end["T29"],D29=end["D29"],net_source=fsum(r["net_source"] for r in series),
                   gross=fsum(abs(r["imbalance"]) for r in series))


def audit(root, out):
    out.mkdir()
    grids = compare_transport(root,out,TYPED,records(root/"faces.csv"),pairs())
    budgets, local, history, profiles = [], [], [], []
    targets = {}
    for mode, trials in grids.items():
        table = list(rows(root/f"{mode}.csv"))
        for trial in trials:
            stages = [r for r in table if r["n"]==trial["n"]]
            shell = list(shell_residuals(root,mode,trial))
            local.extend(shell)
            budgets.append(budget(root,mode,trial,stages,shell))
            targets[mode,trial["n"]] = radial_history(root,mode,trial,history,profiles)
    save(out/"local.csv",local)
    save(out/"budgets.csv",budgets)
    save(out/"times.csv",(r for n in (8,16,32) for r in clocks(n,*(targets[m,n] for m in TYPED))))
    save(out/"history.csv",history)
    save(out/"radial.csv",profiles)
    save(out/"restart.csv",(r for m in TYPED for r in restarts(root,m)))
    save(out/"temperature.csv",(r for m in TYPED for r in estimator(root,m)))
    initial = list(startup(root))
    save(out/"startup.csv",initial)
    save(out/"refinement.csv",refinement(initial))


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
