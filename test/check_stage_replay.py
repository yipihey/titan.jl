"""Compare two complete TR-BDF2 shock replays, including each stage and held H₂ field.

Run with PYTHONPATH=test:scripts. Both directories must be fresh outputs of
the instrumented shock window at the same resolution, with no retry.
"""
from math import isfinite
from pathlib import Path
import sys

from check_cloud_resume import compare_checkpoint, require, table
from cloud_prefix import file_digest
from compare_projection_window import save

LEDGERS = ("conservation.csv","diagnostics.csv","faces.csv","groups.csv",
           "held.csv","lines.csv","powers.csv","radiation_budget.csv","surface.csv")
RESOURCES = ("wall_s","allocated","peak_rss")


def compare(reference,candidate,start,count):
    require(count>0 and start>=0,"Invalid subdivision")
    steps = range(start+1,start+count+1)
    names = {*LEDGERS,"steps.csv"}
    for step in steps:
        names.update((f"step-{step}.h5",f"tr-only-{step}.h5"))
    for root in (reference,candidate):
        actual = {p.name for p in root.iterdir()}
        require(actual==names,f"Unexpected replay files in {root}: {sorted(actual^names)}")
    for name in LEDGERS:
        require(file_digest(reference/name)==file_digest(candidate/name),f"Changed {name}")

    for step,left,right in zip(steps,table(reference/"steps.csv"),table(candidate/"steps.csv"),strict=True):
        for row in (left,right):
            for name in RESOURCES:
                value = float(row.pop(name))
                require(isfinite(value) and value>=0,f"Bad {name} at {step}")
        require(left==right and int(left["ref"])==start+1 and int(left["step"])==step
                and int(left["bin"])==step-start and int(left["retries"])==0,
                f"Different schedule, controller or solver work at {step}")
        for stage in ("tr-only","step"):
            name = f"{stage}-{step}.h5"
            compare_checkpoint(reference/name,candidate/name)
        yield dict(bins=count,**right)


if __name__=="__main__":
    original,trial,out = map(Path,sys.argv[1:4])
    start,*bins = map(int,sys.argv[4:])
    require(bins and bins==sorted(set(bins)),"Expected increasing subdivisions")
    save(out,(row for n in bins for row in compare(original/f"bins-{n}",trial/f"bins-{n}",start,n)))
