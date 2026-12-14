"""Compare reconstructed backward Euler stages to the Run 60 energy ledgers."""
import csv
import math
from pathlib import Path
import sys

from cloud_ledger_balance import consistent, rows


def check(parts, reference):
    def table(name):
        data = list(rows(reference / name))
        first = int(data[0]["step"])
        if first < 1 or [r["step"] for r in data] != list(range(first, first+len(data))):
            raise ValueError("Expected contiguous ordered history")
        return {r["step"]:r for r in data}

    budget = table("conservation.csv")
    rad = table("radiation_budget.csv")
    with (reference/"h2_stages.csv").open() as f:
        stages = {}
        for row in csv.DictReader(f):
            stages.setdefault(int(row["step"]), []).append(row)
    previous = None
    for p in rows(parts):
        k = int(p["step"])
        c, r = budget[k], rad[k]
        if p["step"] != k or p["dt"] != r["dt_s"] or (previous is not None and k!=previous+1):
            raise ValueError("Unmatched stage")
        previous = k
        line, = stages[k]
        if (line["stage"]!="endpoint" or float(line["escaped_erg_s"])!=p["escaped"]
                or p["escaped"]*p["dt"]!=c["h2_escaped_erg"]
                or float(line["held_erg_s"])*p["dt"]!=c["h2_held_erg"]):
            raise ValueError("Different endpoint transfer")
        # The stored H2 relative error sums absolute shell differences.
        # It bounds the field refresh error in any individual shell.
        refresh = p["dt"]*p["gross_line"]*float(line["relative"])
        # These checks apply to the 100 shells and six groups in Run 60.
        consistent(p["radiation"], r["signed_erg"], r["absolute_erg"], 600)
        consistent(p["absolute"], r["absolute_erg"], r["absolute_erg"], 600)
        consistent(p["centre"], r["centre_group1_erg"], abs(p["centre"]), 1)
        changes = [p[name] for name in ("dgas","dgrav","dkin","dturb","drad")]
        consistent(math.fsum(changes), c["dE_tot"], math.fsum(map(abs, changes)), len(changes))
        terms = dict(gas=p["gas_row"] + c["h2_held_erg"],
                     line=c["h2_escaped_erg"] - c["h2_held_erg"],
                     continuum=p["radiation"], momentum=p["momentum"],
                     gravity=math.fsum([p["dgrav"], p["gravity_boundary"], -p["gravity"], -p["temporal"]]),
                     gas_store=p["dgas"] - p["gas_storage"],
                     rad_store=p["drad"] - p["rad_storage"])
        yield dict(step=k, imbalance=c["imbalance"], **terms,
                   remainder=c["imbalance"]-math.fsum(terms.values()),
                   fresh_peak_shell=int(p["peak"]), fresh_peak_erg=p["peak_erg"],
                   refresh_abs_erg=refresh, max_scaled=p["max_scaled"],
                   refresh_scaled=float(line["thermal"]))


if __name__ == "__main__":
    result = list(check(*map(Path, sys.argv[1:])))
    out = csv.DictWriter(sys.stdout, fieldnames=result[0], lineterminator="\n")
    out.writeheader()
    out.writerows(result)
