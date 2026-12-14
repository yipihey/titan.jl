"""Cross-check Run 56 stationary parcel diagnostics from two independent replays.

python3 -B test/check_parcel_limits.py LIMITS_DIR PARCEL_DIR EDDY_DIR
Print all faces with any positive drive at the five saved endpoints.
"""
import csv
from pathlib import Path
import sys


def table(path, flags=False):
    result = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            k = (int(row["step"]), int(row["zone"]))
            if flags:
                k += (row["radiation"],row["frozen"])
            assert k not in result
            result[k] = row
    return result


def check(limits, parcels, eddy):
    p = table(parcels/"parcels.csv")
    c = table(parcels/"convection.csv")
    b = table(eddy/"balance.csv")
    l = table(limits/"limits.csv",True)
    keys = {(s,z) for s in range(160,165) for z in range(1,100)}
    assert keys == p.keys() == c.keys() == b.keys()
    flags = ("true","false")
    assert l.keys() == {(*k,r,f) for k in keys for r in flags for f in flags}
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(("step","zone","r_cm","tau_blob","T_K","Trad_K","LTE_over_3p",
                  "sup","gas_sup","gas_trial_sup","frozen_gas_sup","gas_cp",
                  "outer_gas_cp","gas_gamma","outer_gas_gamma"))
    for k in sorted(keys):
        a = l[*k,"true","false"]
        g = l[*k,"false","false"]
        f = l[*k,"false","true"]
        assert float(a["r_cm"]) == float(p[k]["r_cm"]) == float(c[k]["r_outer_cm"])
        assert float(a["sup"]) == float(b[k]["sup"]) == float(c[k]["sup"]) == float(p[k]["sup"])
        assert float(b[k]["local_acc"]) == float(p[k]["local_acc"]) < 0
        for key in ("w","adv","diffusion","flux"):
            assert float(p[k][key]) == 0
        for key in ("sup","cp","delta"):
            assert float(g[key]) == float(p[k]["gas_"+key])
        for r in flags:
            for frozen in flags:
                row = l[*k,r,frozen]
                if k[1] < 99:
                    other = l[k[0],k[1]+1,r,frozen]
                    for key in ("gamma","cp","delta"):
                        assert row["outer_"+key] == other[key]
                if r == "true" or frozen == "true":
                    assert float(row["sup"]) <= 0 and float(row["trial_sup"]) <= 0
        if max(float(g["sup"]),float(g["trial_sup"])) > 0:
            out.writerow((*k,a["r_cm"],c[k]["tau_blob"],c[k]["T_K"],c[k]["Trad_K"],
                          c[k]["LTE_over_3p"],a["sup"],g["sup"],g["trial_sup"],
                          f["sup"],g["cp"],g["outer_cp"],g["gamma"],g["outer_gamma"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(*map(Path,sys.argv[1:]))
