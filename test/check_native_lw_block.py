"""Verify the restricted LW stage and compare coupled BE replays."""
from pathlib import Path
import csv
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require
from cloud_prefix import valid_advance
from compare_cloud_states import read as state, checkpoint_config, compare
from lw_budget import band


def resolved(row, tol):
    return (row["status"]=="resolved" and int(row["negative"])==int(row["failures"])==0
            and 0 < float(row["lowest"]) and 0<=float(row["bound"])<=1
            and all(0<=float(row[key])<=tol for key in ("gap","energy","flux","delta")))


def stage(root, old, tol):
    matrix = {r["method"]:r for r in read(root/"check/matrix.csv")}
    for method in ("response","full"):
        r = matrix[method]
        require(float(r["centre"])<0 and int(r["negative"])==1, "Unexpected correction")
    motion = []
    for mode in ("endpoint","mean"):
        path = root/"guess"/mode
        last = read(path/"block.csv")[-1]
        require(resolved(last,tol), "Failed midpoint solve")
        shells = [r for r in read(path/"shells.csv") if r["iter"]==last["iter"]]
        end = [r for r in read(root/"guess/end.csv") if r["mode"]==mode]
        energies = []
        for k,(r,b,e) in enumerate(zip(shells,end,old["E_3"],strict=True),1):
            require(int(r["k"])==k==int(b["k"]) and float(b["old"])==e, "Wrong shell")
            # The outer boundary uses the endpoint directly.
            actual = float(r["E"]) - (e if k<len(shells) else 0.)
            require(actual==float(b["E"]) and float(r["F"])==float(b["F"])
                    and (actual+e)>0, "Incorrect TR reconstruction")
            energies.append(actual)
        require([k for k,v in enumerate(energies,1) if v<0]==[3,4,5,8], "Different negative shells")
        motion.append(energies)
    print("Largest endpoint disagreement",max(abs(a-b) for a,b in zip(*motion)),file=sys.stderr)


def case(root, cfg, clock, start, dt, name, parts):
    p = root/name
    expected = tomllib.loads((p/"config.toml").read_text())
    require(expected==cfg, "Unexpected solver change")
    for group in ("state","controller","meta"):
        subprocess.run(["h5diff","-q",start,p/"ck/ck_000000133.h5","/"+group],check=True)
    cost = read(p/"solver.csv")
    require(len(cost)==parts, "Wrong step count")
    tol = cfg["solver"]["newton_tol"]
    _,factor = band(cfg["radiation"]["edges_ev"])
    dose = change = 0.
    largest = 0.
    all_pass = True
    for i,(s,l,c) in enumerate(zip(cost,read(p/"h2_stages.csv"),read(p/"conservation.csv"),strict=True),1):
        require(s["mode"]=="be" and float(s["dt_s"])==dt/parts and
                int(s["rejected_newton"])==int(s["rejected_error"])==0, "Changed interval")
        require(int(s["step"])==133+i==int(l["step"])==int(c["step"]) and
                l["stage"]=="endpoint" and max(float(l["relative"]),float(l["thermal"]))<=
                cfg["solver"]["h2_coupling_tol"], "Line coupling mismatch")
        require(float(c["h2_escaped_erg"])==float(l["escaped_erg_s"])*dt/parts, "Line loss mismatch")
        path = p/f"ck/ck_{133+i:09d}.h5"
        header, stop, fields = state(path,precise=True)
        require(checkpoint_config(header)==cfg and valid_advance(clock,stop,dt/parts) and
                stop==(float(s["time_s"]),float(s["time_lo_s"])), "Inconsistent checkpoint")
        clock = stop
        require(resolved(read(p/f"start-{i}/block.csv")[-1],tol), "Bad predictor")
        end, = read(p/f"end-{i}/block.csv")
        all_pass &= resolved(end,tol)
        if name.startswith("recouple"):
            require(all_pass, "Unresolved strict endpoint")
        require(int(end["negative"])==int(end["failures"])==0 and
                all(0<=float(end[key])<=tol for key in ("gap","energy","flux")),
                "Invalid LW solution or equation defect")
        largest = max(largest,float(end["delta"]))
        require(fields["F_3"][0]==0 and min(fields["E_3"])>0, "Invalid LW state")
        shells = read(p/f"end-{i}/shells.csv")
        for k,(r,e,f) in enumerate(zip(shells,fields["E_3"],
                                     fields["F_3"][1:],strict=True),1):
            require(int(r["k"])==k and float(r["E"])==e and float(r["F"])==f, "Wrong endpoint")
        dose += factor*max(fields["E_3"])*dt/parts
        change += factor*max(abs(float(r["trial_E"])-float(r["E"])) for r in shells)*dt/parts
    return path, dict(name=name,parts=parts,dt_s=dt,time_s=clock[0],time_lo_s=clock[1],
                      newton=sum(int(s["newton"]) for s in cost),gmres=sum(int(s["gmres"]) for s in cost),
                      transfers=sum(int(s["h2_transfers"]) for s in cost),
                      lw_blocks=sum(len(read(q)) for q in p.glob("*/block.csv")),
                      rho_c=fields["rho"][0],T_c=fields["T"][0],h2_c=fields["x_chem_2"][0],
                      lw_delta=largest,lw_exposure=dose,correction_exposure=change,all_pass=all_pass)


def audit(seed, root, cases):
    initial = seed/"ck/ck_000000133.h5"
    header, clock, old = state(initial,precise=True)
    cfg = checkpoint_config(header)
    require(cfg["solver"]["integrator"]=="trbdf2", "Wrong control")
    for p in (r for r in root.iterdir() if r.is_dir() and (r/"boundary.toml").exists()):
        require((p/"boundary.toml").read_bytes()==(seed/"boundary.toml").read_bytes(),
                "Changed cloud boundary")
    stage(root,old,cfg["solver"]["newton_tol"])
    cfg["solver"]["integrator"] = "be"
    dt = float(read(root/"be1/solver.csv")[0]["dt_s"])
    require(dt==32*float(read(seed/"solver.csv")[0]["dt_s"]), "Wrong duration")
    failed = root/"recouple1"
    last = read(failed/f"correct-1-{cfg['solver']['newton_max_iter']}/block.csv")[0]
    retry, = read(failed/"start-2/block.csv")
    require(float(last["delta"])>cfg["solver"]["newton_tol"] and
            retry["status"]=="infeasible_direction" and not (failed/"solver.csv").exists(),
            "Unexpected outcome for strict single-step control")
    trial = [case(root,cfg,clock,initial,dt,*c) for c in cases]
    for i,j in ((0,1),(1,2)):
        shifts = {r["field"]:r["max_abs"] for r in compare(trial[i][0],trial[j][0])}
        print(cases[i][0],cases[j][0],"max changes in T and H2",shifts["T"],
              shifts["x_chem_2"],file=sys.stderr)
    for path, summary in trial:
        for field in compare(trial[-1][0],path):
            if field["field"] in ("T","rho","x_chem_2","E_3","F_3","h2_pops"):
                summary["max_abs_"+field["field"]] = field["max_abs"]
        yield summary


if __name__=="__main__":
    cases = [("be1",1),("be2",2),("recouple2",2)]+[("be"+n,int(n)) for n in sys.argv[3:]]
    rows = list(audit(Path(sys.argv[1]),Path(sys.argv[2]),cases))
    w = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
