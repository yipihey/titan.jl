"""Verify work at the Run 93 step-234 clock, including discarded iterations."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_exchange_trial import cost, path, read, require
from check_native_surface_window import solution
from cloud_prefix import clock


def report(folder):
    source = folder/"window"
    pin = source/"pin"
    trial = folder/"adaptive/bins-1"
    end, = solution(source,trial,194,234,1,control=False,final_only=True)
    cfg = tomllib.loads((source/"config.toml").read_text())
    start = clock(path(source,194),precise=True)[1::2]
    target,original = cost(pin,start,cfg)
    require(target==clock(path(source,234),precise=True)[1::2],"Mismatched reference clock")
    for label,root in (("original",pin),("exchange",trial)):
        native = root==pin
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
                       retries=end["retries"],escaped_erg=end["escaped_erg"],
                       abs_imbalance=end["abs_imbalance"],flux_work=end["flux_work"])
        require(all(data[key]==verified[key] for key in data.keys() & verified.keys()),
                "Incorrect solver or energy totals")
        yield data


if __name__=="__main__":
    records = list(report(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
