"""Check Run 56 timestep replays and sum energy terms on matched clocks."""
import csv
from math import fsum, log2
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_ledger_balance import consistent, rows


def summarize(folder, ledger, trial=None):
    data = list(rows(folder / "gravity.csv"))
    controls = {r["step"]: r for r in rows(ledger / "balance.csv")}
    if trial is not None:
        with (trial / "summary.csv").open() as stream:
            controls = {int(r["step"]):{k:float(v) for k,v in r.items() if k != "model"}
                        for r in csv.DictReader(stream) if r["model"] == "trial"}
    parts = {r["step"]: r for r in rows(ledger / "parts.csv")}
    with (ledger.parent / "solver.csv").open() as stream:
        clocks = {int(r["step"]): r for r in csv.DictReader(stream)}
    used = []
    for step in (229, 240):
        resolutions = list(rows(folder / str(step) / "resolution.csv"))
        if [r["bins"] for r in resolutions] != [1, 2, 4, 8]:
            raise ValueError("Incomplete refinements")
        prev = None
        for result in resolutions:
            n = int(result["bins"])
            group = [r for r in data if r["step"] == step and r["bins"] == n]
            used.extend(group)
            if (result["step"] != step or len(group) != result["accepted"]
                    or list(dict.fromkeys(x["bin"] for x in group)) != list(range(1, n+1))
                    or any(x["bin"] > y["bin"] for x, y in zip(group, group[1:]))):
                raise ValueError("Invalid substep sequence")
            last = group[-1]
            for key in ("time_s", "time_lo_s", "T", "rho"):
                if last[key] != result[key]:
                    raise ValueError(f"Endpoint mismatch in {key}")
            if any(last[k] != float(clocks[step][k]) for k in ("time_s", "time_lo_s")):
                raise ValueError("Refinement missed the target")
            def total(key):
                return fsum(x[key] for x in group)
            dt = parts[step]["dt"]
            consistent(total("dt_used"), dt, dt, len(group))
            consistent(total("imbalance"), result["imbalance_erg"],
                       fsum(abs(x["imbalance"]) for x in group), len(group))
            if n == 1:
                if trial is not None:
                    ref = controls[step]
                    if ref["accepted"] != 1:
                        raise ValueError("Need a single reference step")
                    consistent(last["angular_delta"],ref["storage_gap"],ref["absolute_gap"],100)
                keys = ("imbalance","temporal") if trial is not None else ("imbalance","temporal","angular_delta","gravity")
                for key in keys:
                    # Gravity subtracts integrated powers from potential
                    # changes. The two paths differ in summation order.
                    scale = abs(last["dgrav"]) if key == "gravity" else abs(last[key])
                    consistent(last[key], controls[step][key], scale, 100 if key == "angular_delta" else 3)
            temporal = total("temporal")
            magnitude = fsum(abs(x["temporal"]) for x in group)
            order = log2(prev/magnitude) if prev and magnitude else "missing"
            prev = magnitude
            yield dict(step=step, bins=n, accepted=len(group), dt_max=max(x["dt_used"] for x in group),
                       temporal=temporal, temporal_abs=magnitude, order_abs=order,
                       gravity=total("gravity"), flux_work=total("flux_work"),
                       imbalance=total("imbalance"), angular_delta=total("angular_delta"),
                       with_angular=fsum((total("imbalance"), total("angular_delta"))),
                       rho=last["rho"], T=last["T"], u1=last["u1"], u13=last["u13"])
    if data != used:
        raise ValueError("Unexpected or out-of-order intervals")


if __name__ == "__main__":
    results = list(summarize(*map(Path, sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
