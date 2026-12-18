"""Compare trial solutions over the same physical interval as the failed proposal."""
from math import fsum
from pathlib import Path
import sys

from check_thermal_grid import profiles
from cloud_spectrum import check
from compare_projection_window import records, save


def metrics(name, path, p):
    base = path/str(p)
    steps = list(records(base/"sequence.csv"))
    check(len(steps)==p and all(s["rejected_newton"]==s["rejected_error"]=="0" for s in steps),
          "Recheck work including rejected attempts")
    return work(name,base,steps)


def work(name,base,steps):
    """Include all linear solves and transfers, but Newton counts cover accepted attempts only."""
    costs = list(records(base/"cost.csv"))
    budgets = list(records(base/"radiation.csv"))
    check(steps and [s["step"] for s in steps]==[s["step"] for s in costs]==
          [s["step"] for s in budgets],"Unmatched stage counts")
    def count(field):
        return sum(int(r[field]) for r in steps)
    check(all(int(r["thermal_accepted"])<=int(r["thermal_trials"]) for r in steps),
          "Invalid correction count")
    return dict(method=name,parts=len(steps),newton=count("accepted_newton"),gmres=count("gmres"),
        transfers=count("transfers"),attempts=count("thermal_trials"),accepted=count("thermal_accepted"),
        wall_s=fsum(float(r["wall_s"]) for r in costs),
        compile_s=fsum(float(r["compile_s"]) for r in costs),
        allocated_bytes=sum(int(r["bytes"]) for r in costs),peak_rss_bytes=max(int(r["peak_rss_bytes"]) for r in costs),
        abs_rad_erg=fsum(float(r["absolute_erg"]) for r in budgets),
        signed_rad_erg=fsum(float(r["signed_erg"]) for r in budgets),
        max_ratio=max(float(r["relative"]) for r in budgets),error=max(float(s["err_est"]) for s in steps),
        imbalance_erg=fsum(float(s["imbalance"]) for s in steps),
        escape_erg=fsum(float(s["escaped_erg"]) for s in steps))


def pairs(root,left,right,p):
    a,b = (root/k/str(p) for k in (left,right))
    final = None
    for i,(one,two) in enumerate(zip(records(a/"sequence.csv"),records(b/"sequence.csv"),strict=True),1):
        check(all(one[key]==two[key] for key in ("step","goal","time_s","time_lo_s","dt_s")),
              "Different step or clock")
        final = f'trial-{one["step"]}.h5'
    check(final and i==p, "Missing endpoints")
    for row in profiles(a/final,b/final):
        yield dict(left=left,right=right,parts=p,**row)


def compare(root,out,methods):
    out.mkdir()
    save(out/"effort.csv",(metrics(name,root/name,n) for name in methods for n in (1,2,4)))
    save(out/"paired.csv",(r for left,right in zip(methods,methods[1:])
                           for n in (1,2,4) for r in pairs(root,left,right,n)))


if __name__=="__main__":
    compare(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
