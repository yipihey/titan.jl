"""Compare the final Newton rows to the independently replayed TR-BDF2 stages."""
import csv
import math
from pathlib import Path
import sys

from check_radiation_trace import budget, check_stage, rows


def audit(trace, reference, step):
    run, ref = trace / step, reference / step
    control = rows(ref / "substeps.csv")[0]
    trial, = rows(run / "substeps.csv")
    assert trial["step"] == step and trial["mode"] == "trbdf2"
    assert all(trial[k] == control[k] for k in
               ("dt_used", "time_s", "time_lo_s", "niters", "gmres", "rejected_error", "rejected_newton"))
    dt = float(trial["dt_used"])
    parts = ("tr", "bdf")
    radiation = [check_stage(run, part, dt, 1e-6) for part in parts]
    saved = rows(ref / "radiation.csv")[0]
    assert all(v == float(saved[k]) for k,v in budget(radiation,"reported").items())
    flow = rows(ref / "convection.csv")[0]
    final = float(flow["final_g"])
    initial_x = float(flow["initial_x"])
    chemical = rows(ref / "rows.csv")[:2]
    reconstruction = []
    for part,stage,central in zip(parts, radiation, chemical, strict=True):
        rad,h,metrics,state = stage
        raw = rows(run / (part + "-species.csv"))
        assert len(raw) == 2*len(state["T"])
        assert central["bins"] == "1" and float(central["weight"])*float(central["h"]) == h
        for j,row in enumerate(raw):
            k,s = divmod(j,2)
            assert int(row["shell"]) == k+1 and row["species"] == ("H2","HD")[s]
            assert row["mask"] in ("true","false")
            r = {name:float(v) for name,v in row.items() if name not in ("reason","species","mask")}
            assert all(map(math.isfinite,r.values()))
            assert r["x"] == state[("x_chem_2","x_chem_6")[s]][k]
            assert all(r[name] == rad[6*k][name] for name in ("dt","theta","tol","tr","cap","iteration","mass"))
            assert row["reason"] == metrics["reason"] and r["new_mass"] > 0
            assert r["scale"] >= 0 and 0 <= r["weight"] <= 1
            scale = r["scale"] or 1.
            assert abs(r["newton"])/scale*r["weight"] <= r["tr"] <= r["cap"]
            for key,metric in (("newton","merit"),("reported","snapshot_merit")):
                assert r[metric] == r["weight"]*abs(r[key])/scale
            if j == 0:
                assert float(central["tracer"]) == r["reported"]
                assert float(central["chemistry"]) == r["chem_g_s"]
                reconstruction.append(h*(r["reported"]-initial_x*float(central["mass"]))/final)
            if k == 0:
                yield dict(step=step,stage=part,**row,
                           newton_x=h*r["newton"]/final,reported_x=h*r["reported"]/final,
                           scale_x=h*scale/final,changed=sum(a["newton"] != a["reported"] for a in raw[s::2]),
                           radiation_changed=metrics["different"],radiation_change_erg=metrics["change_erg"])
    assert math.fsum(reconstruction) == float(rows(ref / "gap.csv")[0]["residual_x"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    output = [row for step in sys.argv[3:] for row in audit(Path(sys.argv[1]),Path(sys.argv[2]),step)]
    writer = csv.DictWriter(sys.stdout, fieldnames=output[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(output)
