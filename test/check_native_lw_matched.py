"""Run 84 uses the IR power matching solver and a different radial grid."""
import csv
import math
from pathlib import Path
import sys

from check_native_cloud_lw import read, require
from check_native_lw_collocation import evaluate
from check_native_lw_block import resolved
from compare_cloud_states import compare, read as state, checkpoint_config
from lw_budget import paired_peaks
from native_collapse import verify_lines


def differences(ref, ck):
    changes = {r["field"]:r["max_abs"] for r in compare(ref,ck)}
    return {k:changes[k] for k in ("T","rho","x_chem_2","E_3","F_3","h2_pops")}


def control(seed):
    a,b = read(seed/"solver.csv")
    require([int(s["step"]) for s in (a,b)] == [105,106] and
            float(a["dt_s"]) == float(b["dt_s"]), "Wrong control steps")
    dt = float(a["dt_s"])
    header, _, data = state(seed/"ck/ck_000000104.h5", precise=True)
    cfg = checkpoint_config(header)
    require(len(data["T"]) == 86 and cfg["radiation"]["matched_ir"], "Wrong solver or mesh")
    lines = read(seed/"h2_stages.csv")
    energy = read(seed/"conservation.csv")
    require(len(lines) == 4 and len(energy) == 2, "Missing energy ledger")
    for i, row in enumerate(energy):
        verify_lines(lines[2*i:2*i+2],row,dt,cfg["solver"]["h2_coupling_tol"])
    return dt, cfg["solver"]["newton_tol"]


def verify_rejected_trial(root, tol):
    full = root/"full"
    # This trial is deliberately excluded from the usable replays.
    row, = read(full/"solver.csv")
    require(int(row["step"]) == 105 and row["mode"] == "trbdf2", "Missing trial")
    before, = read(full/"end-1/block.csv")
    require(float(before["flux"]) > tol and float(before["gap"]) > tol, "Expected flux failure")
    return before


def results(root):
    seed = root/"seed"
    dt,tol = control(seed)
    failed = verify_rejected_trial(root,tol)
    ref = seed/"ck/ck_000000106.h5"
    for name,n in (("checked",1),("split",2)):
        path = root/name
        ck, record = evaluate(seed,path,n,104,2*dt)
        failed_dirs = sorted(path.glob("failed-*"))
        for folder in failed_dirs:
            update = path/folder.name.replace("failed-", "update-")
            orig, = read(folder/"block.csv")
            steps = read(update/"block.csv")
            # The diagnostic has zero iteration budget. The update probe
            # sees the same equations with a positive iteration budget.
            require(orig["status"] == "budget" and steps[0]["status"] == "update" and
                    all(orig[k] == steps[0][k] for k in orig if k != "status") and
                    resolved(steps[-1],tol), "Invalid LW re-solve")
        if n == 1:
            require(failed_dirs and read(failed_dirs[0]/"block.csv")[0] == failed,
                    "Failed to reproduce observed flux defect")
        else:
            # Both original clocks must also agree at the intermediate step.
            differences(seed/"ck/ck_000000105.h5", path/"ck/ck_000000105.h5")
        diffs = differences(ref,ck)
        field = paired_peaks(ref,ck)
        ledger = read(path/"conservation.csv")
        yield dict(method=name, corrections=len(failed_dirs), **record,
                   escaped_erg=math.fsum(float(r["h2_escaped_erg"]) for r in ledger),
                   flux_work=math.fsum(float(r["flux_work"]) for r in ledger),
                   lw_relative_sup=field["relative_sup"],
                   **{"max_abs_"+k:v for k,v in diffs.items()})


def budgets(root):
    """Expose signed step errors before adding them over the common time span."""
    for name in ("seed","full","checked","split"):
        path = root/name
        energy = read(path/"conservation.csv")
        rad = read(path/"radiation_budget.csv")
        lines = read(path/"h2_stages.csv")
        for i, (s,c,r) in enumerate(zip(read(path/"solver.csv"), energy, rad, strict=True)):
            step = int(s["step"])
            require(int(c["step"]) == int(r["step"]) == step, "Ledger rows out of order")
            dt = float(s["dt_s"])
            verify_lines(lines[2*i:2*i+2], c, dt, 1.e-6)
            imbalance = float(c["imbalance"])
            require(float(c["dE_tot"])+float(c["flux_work"])-float(c["src_net"]) == imbalance,
                    "Inconsistent global energy ledger")
            exchange = float(c["h2_escaped_erg"])-float(c["h2_held_erg"])
            radiation = float(r["signed_erg"])
            work = float(c["flux_work"])
            yield dict(name=name, step=step, dt=dt, gmres=s["gmres"], transfers=s["h2_transfers"],
                       imbalance=imbalance, flux_work=work, relative_to_work=abs(imbalance/work),
                       lines=exchange, continuum=radiation, gross_continuum=float(r["absolute_erg"]),
                       remaining=imbalance-exchange-radiation)


def gas_power(root, powers):
    """Locate energy closure errors using the actual accepted residuals."""
    data = read(powers)
    require(len(data) == 4*86, "Missing stages")
    balances = [row for row in budgets(root) if row["name"] == "split"]
    for i, record in enumerate(balances):
        stages = []
        for stage in (1,2):
            rows = [r for r in data if int(r["id"]) == 2*i+stage]
            require([int(r["k"]) for r in rows] == list(range(1,87)) and
                    all(int(r["step"]) == record["step"] for r in rows), "Wrong stage")
            stages.append(rows)
        q = [float(a["gas"])+float(b["gas"]) for a,b in zip(*stages,strict=True)]
        rad = math.fsum(float(r["continuum"]) for rows in stages for r in rows)
        # The power audit sums over groups first. Bound the difference
        # by ordinary roundoff relative to the unsigned continuum ledger.
        require(abs(rad-record["continuum"]) <= 2*86*6*math.ulp(1.)*record["gross_continuum"],
                "Continuum quadrature mismatch")
        peak = max(range(len(q)),key=lambda k: abs(q[k]))
        gas = math.fsum(q)
        yield dict(step=record["step"], imbalance=record["imbalance"],
                   lines=record["lines"], continuum=rad, gas=gas,
                   gross_gas=math.fsum(abs(float(r["gas"])) for rows in stages for r in rows),
                   peak_shell=peak+1, peak_erg=q[peak],
                   midpoint_ratio=max(abs(float(r["ratio"])) for r in stages[0]),
                   endpoint_ratio=max(abs(float(r["ratio"])) for r in stages[1]),
                   other=record["remaining"]-gas)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if sys.argv[2:3] == ["--gas"]:
        rows = list(gas_power(root,Path(sys.argv[3])))
    else:
        report = budgets if sys.argv[2:] == ["--balances"] else results
        rows = list(report(root))
    w = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
