"""Compare independent matched-clock trials against the archived weighted run."""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_ledger_balance import consistent, rows
from compare_cloud_states import read, shell_volume


def check_snapshot(run, root, model, result, ir):
    """Independently recover each integrated energy change from HDF5."""
    step = int(result["step"])
    _, _, start = read(run / f"ck/ck_{step-1:09d}.h5", precise=True)
    _, clock, end = read(root / str(step) / "bins-1.h5", precise=True)
    if clock != (result["time_s"],result["time_lo_s"]) or start["r"] != end["r"]:
        raise ValueError("Wrong time or mesh")
    if "ir_lo" in start or ("ir_lo" in end) != (model == "trial"):
        raise ValueError("Unexpected precision record")
    for i, E in enumerate(start["E_1"]):
        V = shell_volume(*start["r"][i:i+2])
        low = end["ir_lo"][i] if model == "trial" else 0.
        delta = math.fsum((end["E_1"][i],-E,low))*V
        terms = [x["change"] for x in ir if x["k"] == i+1]
        # Each subinterval forms a difference, adds the tail and
        # multiplies by volume. Allow one ulp per operation.
        consistent(delta,math.fsum(terms),math.fsum(map(abs,terms)),3*(len(terms)+1))


def summarize(folder, surface, run=None):
    controls = list(rows(surface / "weighted/resolution.csv"))
    frozen = list(rows(surface / "ledger/frozen.csv"))
    if [r["step"] for r in controls] != [229,240,244,251] or len(frozen) != 19:
        raise ValueError("Missing archived cases")
    for model in ("control", "trial"):
        root = folder / model
        energy = list(rows(root / "energy.csv"))
        cells = list(rows(root / "ir.csv"))
        if {r["step"] for r in energy+cells} != {x["step"] for x in controls}:
            raise ValueError("Missing or unexpected interval")
        for ref in controls:
            step = int(ref["step"])
            result, = rows(root / str(step) / "resolution.csv")
            if model == "control" and result != ref:
                raise ValueError("Did not reproduce the weighted control")
            if any(ref[k] != result[k] for k in ("step", "time_s", "time_lo_s")):
                raise ValueError("Unmatched endpoint")
            group = [r for r in energy if r["step"] == step]
            ir = [r for r in cells if r["step"] == step]
            if ([r["substep"] for r in group] != list(range(1, int(result["accepted"])+1))
                    or [(r["substep"], r["dt"], r["k"]) for r in ir] !=
                    [(r["substep"], r["dt"], k) for r in group for k in range(1,101)]):
                raise ValueError("Missing substep or IR shell")
            for r in ir:
                consistent(r["high"]+r["low"],r["change"],abs(r["high"])+abs(r["low"]),3)
            if all(x["low"] == 0 for x in ir) != (model == "control"):
                raise ValueError("Missing or unexpected low parts")
            if run is not None:
                check_snapshot(run,root,model,result,ir)
            consistent(math.fsum(r["imbalance"] for r in group), result["imbalance_erg"],
                       math.fsum(abs(r["imbalance"]) for r in group),len(group))
            shells = {x["shell"] for x in frozen if x["step"] == step}
            selected = [r for r in ir if r["k"] in shells]
            gaps = [r["angular"]-r["change"] for r in ir]
            misses = [r["angular"]-r["change"] for r in selected]
            rows_abs = math.fsum(abs(r["tr"])+abs(r["bdf"]) for r in ir)
            yield dict(model=model, step=step, accepted=len(group), imbalance=result["imbalance_erg"],
                       temporal=math.fsum(r["temporal"] for r in group),
                       signed_ir=math.fsum(r["tr"]+r["bdf"] for r in ir), absolute_ir=rows_abs,
                       storage_gap=math.fsum(gaps), absolute_gap=math.fsum(map(abs,gaps)),
                       frozen_ray=math.fsum(r["angular"] for r in selected),
                       frozen_change=math.fsum(r["change"] for r in selected),
                       frozen_miss=math.fsum(map(abs,misses)),
                       u1=group[-1]["u1"],u13=group[-1]["u13"],T=result["T"],rho=result["rho"])


if __name__ == "__main__":
    outputs = list(summarize(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout, fieldnames=outputs[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(outputs)
