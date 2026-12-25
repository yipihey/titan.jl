"""Check matched startup steps and summarize one-core fixed-grid timings."""
from math import fsum
from pathlib import Path
from statistics import median
import sys

from cloud_prefix import file_digest
from graded_branch_report import read, verify_energy
from graded_crossing import write


def main(folder,out):
    summary = []
    rows = []
    for n in (209,100,60):
        root = folder/f"cloud{n}"
        steps = read(root/"solver.csv")[:10]
        stages = read(root/"h2_stages.csv")[:20]
        budget = read(root/"conservation.csv")[:10]
        verify_energy(steps,stages,budget)
        clocks = [(s["step"],s["time_s"],s["time_lo_s"],s["dt_s"]) for s in steps]
        config = file_digest(root/"config.toml")
        if [int(s["step"]) for s in steps]!=list(range(1,11)):
            raise ValueError("Incomplete timing window")
        if n==209:
            reference, baseline = clocks, config
        if clocks!=reference or config!=baseline:
            raise ValueError("Different physical clocks or configuration")
        warm = steps[1:]
        wall = [float(s["wall_s"]) for s in warm]
        total = fsum(wall)
        if n==209:
            original = total
        rows.extend(dict(n=n,**s) for s in steps)
        summary.append(dict(n=n,wall_s=total,median_wall_s=median(wall),
                            speedup=original/total,physical_s=fsum(float(s["dt_s"]) for s in warm),
                            transfers=sum(int(s["h2_transfers"]) for s in warm),
                            newton=sum(int(s["newton"]) for s in warm),
                            h2_escaped_erg=fsum(float(s["h2_escaped_erg"]) for s in budget[1:]),
                            config_sha256=config))
    write(out/"startup.csv",rows)
    write(out/"timing.csv",summary)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
