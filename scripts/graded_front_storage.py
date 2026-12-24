"""Sum adjacent equal-clock Run 110 endpoint differences by radial band."""
from math import fsum
from pathlib import Path
import sys

from compare_line_profiles import write_table
from graded_branch_energy import TERMS, read


def bands(rows, *, trial=False):
    refinements = (2,) if trial else (2,4)
    if [(r["step"],r["bins"],r["k"]) for r in rows] != [
            (769,n,k) for n in refinements for k in range(1,210)]:
        raise ValueError("Expected complete step 769 refinement differences")
    for n in refinements:
        for first,last in ((1,57),(58,62),(63,199),(200,209)):
            shells = [r for r in rows if r["bins"]==n and first<=r["k"]<=last]
            sums = {key:fsum(r[key] for r in shells) for key in TERMS}
            yield dict(bins=n,first=first,last=last,**sums,total=fsum(sums.values()))


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("increments",type=Path)
    parser.add_argument("--trial",action="store_true",help="Only the 2 minus 1 comparison")
    args = parser.parse_args()
    write_table(sys.stdout,list(bands(read(args.increments),trial=args.trial)))
