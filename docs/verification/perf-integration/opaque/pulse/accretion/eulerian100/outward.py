"""Extend the spacing transition outwards, preserving all finer radial faces."""
import csv
import math
from pathlib import Path
import sys

from frozen_ramp import project, ramp, work
from profiles import checkpoint


def extend(r, blocks, graded):
    # Each added four-way split gives three extra zones. A grade of
    # 4*blocks starts exactly at the old transition, leaving the core fixed.
    left = 144
    if blocks<1 or left+5*blocks>=len(r):
        raise ValueError("invalid span")
    fine = []
    for j in range(left,left+blocks):
        fine.extend(r[j]*(r[j+1]/r[j])**(p/4) for p in range(4))
    target = r[:left]+fine+r[left+blocks:]
    return ramp(target,4*blocks,left+4*blocks) if graded else target


def compare(data):
    _,r,_,_ = data
    yield [0,0,"native",*work(data,137,163)]
    for blocks in (1,2,3):
        for graded in (False,True):
            target = extend(r,blocks,graded)
            for model in ("infall","local"):
                trial = project(data,target,model)
                yield [blocks,4*blocks*graded,model,*work(trial,137,163+blocks*3)]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step blocks grade_log model incoming_g_s peak_abs_deficit gravity kinetic visc sum".split())
    for step in map(int,sys.argv[2:]):
        _,data = checkpoint(Path(sys.argv[1]),step,209,("m","r","u","rho"))
        for n,grade,model,*values in compare(data):
            writer.writerow([step,n,grade,model,*(f"{x:.10g}" for x in values)])
