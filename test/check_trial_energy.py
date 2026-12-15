"""Cross-check trial endpoints against the accumulated accepted step ledger."""
import math
from pathlib import Path
import sys

from check_radiation_trace import rows, save
from compare_cloud_states import read


def reconcile(folder):
    summary = []
    for part in rows(folder/"components.csv"):
        n = int(part["n"])
        d = folder/f"bins-{n}"
        seq = rows(d/"sequence.csv")
        assert len(seq)==n
        _,t,s = read(d/f"trial-{seq[-1]['step']}.h5",precise=True)
        if not summary:
            assert n==1
            goal,base,first = t,s,float(part["interval"])
        assert t==goal and s["r"]==base["r"]
        def amounts(key):
            return [float(r[key]) for r in seq]
        def total(key):
            return math.fsum(amounts(key))
        def check(x,terms):
            # Each saved term and the independent sum was rounded.
            # Bound by one spacing per term on the gross sum scale.
            gross = math.fsum(map(abs,terms))
            assert math.isfinite(gross) and abs(math.fsum(terms)-x) <= (len(terms)+1)*math.ulp(gross)
        for r in seq:
            check(float(r["imbalance"]),[float(r["dE_tot"]),float(r["flux_work"]),-float(r["src_net"])])
        check(float(part["interval"]),amounts("dE_tot"))
        check(float(part["offset"]),[float(part["interval"]),-first])
        check(float(part["offset"]),[float(part[k]) for k in ("E_int","E_kin","E_turb","E_rad","E_grav")])
        check(float(part["E_int"]),[float(part["de"]),float(part["dm"])])
        esc = total("escaped_erg")
        im = amounts("imbalance")
        assert min(amounts("escaped_erg"))>0
        largest = max(abs(a)/b for a,b in zip(im,amounts("escaped_erg"),strict=True))
        def ulps(key):
            v = base[key][-1]
            return (s[key][-1]-v)/math.ulp(v)
        summary.append(dict(n=n,step_s=float(seq[-1]["dt_s"]),escaped=esc,work=total("flux_work"),
            imbalance=total("imbalance"),absolute_over_escape=math.fsum(map(abs,im))/esc,
            peak_over_escape=largest,outer_rho_ulps=ulps("rho"),outer_T_ulps=ulps("T")))
    return summary


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    path = Path(sys.argv[1])
    save(path/"ledger.csv",reconcile(path))
