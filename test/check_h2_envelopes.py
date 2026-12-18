"""Summarize alternating pairs only after checking identical H2 results."""
from itertools import groupby
from pathlib import Path
from statistics import median
import sys

from cloud_spectrum import check
from compare_projection_window import records, save


def comparisons(root):
    counts = list(records(root/"support.csv"))
    for source in ("direct", "relative"):
        groups = groupby(records(root/(source+".csv")), lambda r: (r["run"],r["step"]))
        for support, (key, pairs) in zip(counts, groups, strict=True):
            check(key == (support["run"], support["step"]), "Missing transfer")
            total, active, local, pop, diag = (int(support[k]) for k in
                ("total","active","local_bins","population","diagnostic"))
            check(0 < local <= pop <= diag <= active <= total and 2*diag == pop+active,
                  "Invalid ray counts")
            rows = list(pairs)
            check([int(r["pair"]) for r in rows] == [1,2,3,4], "Unpaired timings")
            check(all(r["converged"] == "true" and int(r["lines"]) == 231 for r in rows),
                  "Unconverged lines")
            for column in ("nz","niters","max_dp","rays","bins","escape_erg_s"):
                check(len({r[column] for r in rows}) == 1, "Transfer changed across pairs")
            base, trial = ([float(r[k]) for r in rows] for k in ("base_s","trial_s"))
            delta = [int(r["trial_bytes"])-int(r["base_bytes"]) for r in rows]
            yield dict(control=source,run=key[0],step=key[1],base_s=median(base),
                       trial_s=median(trial),saved_fraction=1-median(trial)/median(base),
                       faster_pairs=sum(t<b for t,b in zip(trial,base)),extra_bytes=median(delta),
                       population_saved=1-pop/active,diagnostic_saved=1-diag/active)


if __name__ == "__main__":
    folder, out = map(Path,sys.argv[1:])
    save(out,comparisons(folder))
