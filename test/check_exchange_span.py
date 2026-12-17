"""Verify work at a fixed Run 93 clock, including discarded iterations."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_exchange_trial import cost, path, read, require
from check_native_surface_window import solution
from cloud_prefix import clock


def report(folder,first=194,last=234,arms=None,*,allow_be=False,matched=None):
    source = folder/"window"
    pin = source/"pin"
    if arms is None:
        arms={"exchange":folder/"adaptive"}
    trials = {label:base/"bins-1" for label,base in arms.items()}
    endpoints = {}
    for label,trial in trials.items():
        if matched is not None and label==matched[0]:
            records=solution(source,trial,first,last,1,control=False,replay=trials[matched[1]])
            # Each reference interval can include retries and several accepted steps.
            # Check energy within each interval in solution(). Regrouping those sums
            # can give different final rounding from the flat sum below.
            keys=("accepted","gmres","retries")
            endpoints[label]=dict(elapsed_s=records[-1]["elapsed_s"],
                                  **{key:math.fsum(r[key] for r in records) for key in keys})
        else:
            endpoints[label],=solution(source,trial,first,last,1,control=False,final_only=True)
    cfg = tomllib.loads((source/"config.toml").read_text())
    start = clock(path(source,first),precise=True)[1::2]
    target,original = cost(pin,start,cfg,allow_be=allow_be)
    require(target==clock(path(source,last),precise=True)[1::2],"Mismatched reference clock")
    require([int(r["step"]) for r in read(pin/"solver.csv")]==list(range(first+1,last+1)),
            "Missing reference steps")
    for label,root in (("original",pin),*trials.items()):
        native = root==pin
        end = next(iter(endpoints.values())) if native else endpoints[label]
        events = read(root/("solver.csv" if native else "steps.csv"))
        ledger = read(root/"conservation.csv")
        def count(key):
            return sum(int(e[key]) for e in events)
        def total(key):
            return math.fsum(float(r[key]) for r in ledger)
        lost = count("rejected_newton")+count("rejected_error") if native else count("retries")
        data = dict(case=label,elapsed_s=end["elapsed_s"],steps=len(events),retries=lost,
                    accepted_newton=count("newton"),linear=count("gmres"),
                    transfers=count("h2_transfers" if native else "transfers"),
                    solver_s=math.fsum(float(e["wall_s"]) for e in events),
                    peak_error=max(float(e["error_estimate"]) for e in events),
                    escaped_erg=total("h2_escaped_erg"),
                    abs_imbalance=math.fsum(abs(float(r["imbalance"])) for r in ledger),
                    flux_work=total("flux_work"))
        verified = original if native else dict(steps=end["accepted"],linear=end["gmres"],
                       retries=end["retries"],**{k:end[k] for k in ("escaped_erg","abs_imbalance","flux_work") if k in end})
        require(all(data[key]==verified[key] for key in data.keys() & verified.keys()),
                "Incorrect solver or energy totals")
        yield data


if __name__=="__main__":
    records = list(report(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
