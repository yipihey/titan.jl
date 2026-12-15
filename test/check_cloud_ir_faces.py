"""Audit the step 595 control and matched substeps at the transition."""
import csv
from decimal import localcontext
import math
from pathlib import Path
import sys

from check_radiation_trace import rows, GAMMA, C2
from cloud_ir_chords import report, stages, power_limits
from cloud_prefix import pinned_provenance
from cloud_ray_balance import history, energy_pairs, ray_grid
from compare_cloud_states import read

C = 2.99792458e10
ZONE = 28


def verify_faces(folder, guard):
    details = []
    failed = []
    for i,data,old in stages(folder):
        assert i==len(details)+1
        x,y = data[ZONE-2:ZONE]
        row = report(data,old,ZONE,0)
        # Test all shells against both necessary conditions. Record the
        # largest power fraction elsewhere so the closest pass is visible.
        rest = []
        for k,face in enumerate(data,1):
            if k==ZONE:
                continue
            bound = power_limits(data,old,k)
            upper = min(bound["native_limit_c"],bound["continuous_limit_c"])
            assert 0<upper and face["lab_c"]<=upper, (i,k,face["lab_c"],upper)
            rest.append((face["lab_c"]/upper,k))
        row["max_other_fraction"],row["max_other_shell"] = max(rest)
        for name in ("native","continuous"):
            row[name+"_ratio"] = y["lab_c"]/row[name+"_limit_c"]
            assert row[name+"_ratio"]>1
        assert 0<row["lower_c"]<=row["propagated_c"]<=row["upper_c"]<=row["native_limit_c"]
        assert 0<row["min_mean"]<=row["boundary_mean"]<=row["max_mean"]
        cap = y["V"]*(y["chi"]+1/y["h"])
        source = y["bath"]+(y["emit"]+row["previous_excess"]/y["h"])/(y["chi"]+1/y["h"])
        independent = source+(x["lab_c"]-y["lab_c"])/cap
        for side,face in zip(("in","out"),(x,y)):
            power = 4*math.pi*face["r"]**2*(face["F"]+face["edge_flux"])+face["adv"]+face["work"]
            assert math.isclose(power/C,face["lab_c"],rel_tol=16*sys.float_info.epsilon)
            row[side+"_ray_error"] = abs(row["ray_"+side+"_c"]/face["ray_c"]-1)
        row["mean_error"] = abs(row["J"]/y["J"]-1)
        row["balance_error"] = abs(independent-y["J"]-y["shift"])/y["J"]
        row["source"] = source
        row["raw_corrected"] = y["J"]+y["shift"]
        row["residual_erg_s"] = y["energy_row"]
        row["defect_erg_s"] = (y["E"]-row["raw_corrected"])*cap*C
        row["end_E"] = y["end_E"]
        row["bad"] = y["bad"]
        # Independent geometry, direction subtraction and storage
        # integration. Bound roundoff on the raw positive ray scale,
        # never on a nearly vanishing shifted energy.
        assert max(row[k] for k in ("in_ray_error","out_ray_error","mean_error","balance_error")) < 1e-12
        if not y["ok"]:
            failed.append(i)
        assert y["bad"] == (not y["ok"]) == (row["raw_corrected"]<=0)
        details.append(row)
    assert failed[:2]==[2,3]
    reference, = [row for row in rows(guard/"infrared.csv") if row["bad"]=="true"]
    for key in ("dt","theta","raw_corrected","end_E"):
        field = {"raw_corrected":"mean","end_E":"energy"}.get(key,key)
        assert details[1][key]==float(reference[field])
    assert dict(details[1],id=3)==details[2]
    return details


def check(root, prefix, folder, guard):
    manifest = prefix/"prefix.sha256"
    pinned_provenance(root,manifest,[0,594,595])
    records = verify_faces(folder,guard)
    initial,r,bath,shells = ray_grid(root/"ck"/"ck_000000000.h5")
    cfg,end,base = read(root/"ck"/"ck_000000595.h5",precise=True)
    assert cfg==initial
    last = 0
    by_bins = {}
    for s,e in zip(rows(folder/"substeps.csv"),rows(folder/"ends.csv"),strict=True):
        n = int(e["bins"])
        assert e["bins"]==s["bins"] and e["bin"]==s["bin"]
        assert s["mode"]=="trbdf2" and int(s["rejected_error"])==0
        stop = int(e["last"])
        attempts = records[last:stop]
        assert len(attempts)==(5 if n==1 else 2)
        assert int(s["rejected_newton"])==(1 if n==1 else 0)
        for point,dt,theta in zip(attempts[-2:],(GAMMA,C2),(.5,1.),strict=True):
            assert point["ok"] and point["theta"]==theta and point["dt"]==dt*float(s["dt_used"])
        by_bins.setdefault(n,[]).append((s,attempts[-1]))
        last = stop
    assert last==len(records)
    summary = []
    k = ZONE-1
    previous = None
    for s in rows(folder/"resolution.csv"):
        n = int(s["bins"])
        path = folder/f"bins-{n}.h5"
        cfg,clock,state = read(path,precise=True)
        assert cfg==initial and clock==end and r==state["r"]
        if n==1:
            assert state==base
        steps = by_bins.pop(n)
        assert len(steps)==n==int(s["accepted"])
        point = steps[-1][1]
        low,pairs = energy_pairs(bath,shells,history(path,len(shells)),state["E_1"],state["ir_lo"])
        E,J = pairs[k]
        assert float(E)==point["end_E"] and low>0
        summary.append(dict(bins=n,accepted=len(steps),gmres=sum(int(sub["gmres"]) for sub,_ in steps),
            native_ratio=point["native_ratio"],continuous_ratio=point["continuous_ratio"],
            boundary_mean=point["boundary_mean"],
            E=float(E),stored_gap=float((E-J)/E),J=point["J"],corrected=point["raw_corrected"],
            delta_E=None if previous is None else float(E)-previous,inner_E=state["E_1"][k-1],
            outer_E=state["E_1"][k+1],inner_F=state["F_1"][k],outer_F=state["F_1"][k+1],
            T=state["T"][k],rho=state["rho"][k],escape=float(s["escaped_erg"]),
            imbalance=float(s["imbalance_erg"])))
        previous = float(E)
    assert not by_bins and [s["bins"] for s in summary]==[1,2,4,8]
    pinned_provenance(root,manifest,[0,594,595])
    return records,summary


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with localcontext() as ctx:
        ctx.prec = 80
        data,summary = check(*map(Path,sys.argv[1:5]))
    for filename,items in zip(("budget.csv","matched.csv"),(data,summary)):
        with (Path(sys.argv[5])/filename).open("x") as f:
            writer = csv.DictWriter(f,fieldnames=items[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(items)
