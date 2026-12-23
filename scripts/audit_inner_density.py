"""Bracket first upward density crossings in graded z19 clouds."""
import argparse
import csv
import json
import math
from pathlib import Path

from cloud_prefix import history
from compare_cloud_states import read, checkpoint_config

M_H = 1.6735575e-24
SOURCES = {101: "471c4992f6764ec7adf0d98cc9ce6da837f76fbd",
           137: "c345dfc6dfb77613edfb78a377a5488ab1b81847",
           209: "682e39d622607d96ae9c50b7fc493e02eb69af54"}
X = 0.75


def crossing(rows, level):
    for i, row in enumerate(rows):
        proxy = float(row["logn_c"])
        if not math.isfinite(proxy):
            raise ValueError("Nonfinite central density")
        if proxy + math.log10(X) >= level:
            if i == 0:
                raise ValueError("Level already reached at initialization")
            return i
    raise ValueError(f"No crossing yet for {level}")


def samples(root, zones, stop, levels):
    if json.loads((root / "provenance.json").read_text())["git"] != SOURCES[zones]:
        raise ValueError("Wrong source revision")
    _, rows = history(root / "diagnostics.csv", ((i, None) for i in range(stop+1)))
    cache = {}

    def state(i):
        if i not in cache:
            path = root / "ck" / f"ck_{i:09d}.h5"
            cfg, t, s = read(path, include_h2=False, precise=True)
            x = checkpoint_config(cfg)["microphysics"]["x_primordial"]
            if x != X or len(s["T"]) != zones or s["r"][0] or s["u"][0]:
                raise ValueError("Unexpected grid, composition or central boundary")
            if t != (float(rows[i]["time_s"]), float(rows[i]["time_lo_s"])):
                raise ValueError("History and checkpoint clocks differ")
            logn = math.log10(x * s["rho"][0] / M_H)
            if not math.isclose(logn, float(rows[i]["logn_c"])+math.log10(x),
                                rel_tol=0, abs_tol=8*math.ulp(logn)):
                raise ValueError("Density convention mismatch")
            j = {101:1,137:2,209:4}[zones]
            cache[i] = dict(step=i, time_s=t[0], time_lo_s=t[1], log_nH=logn,
                            T_K=s["T"][0], xH2=s["x_chem_2"][0],
                            radius_cm=s["r"][j], velocity_cm_s=s["u"][j])
        return cache[i]

    for level in levels:
        i = crossing(rows,level)
        a,b = state(i-1),state(i)
        if not a["log_nH"] < level <= b["log_nH"]:
            raise ValueError("Checkpoints do not bracket density")
        w = (level-a["log_nH"])/(b["log_nH"]-a["log_nH"])
        for label,r in (("lower",a),("upper",b)):
            yield dict(zones=zones, target=level, side=label, weight_upper=w, **r)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("fine", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("stop", type=int)
    p.add_argument("levels", nargs="+", type=float)
    args = p.parse_args()
    rows = [r for n,root in ((101,args.base),(137,args.fine))
            for r in samples(root,n,args.stop,args.levels)]
    if len({r["radius_cm"] for r in rows}) != 1:
        raise ValueError("Selected faces are not common to both fixed grids")
    with args.out.open("x",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
