"""Compare integrated matched IR and archived, independently audited offline trials."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

from compare_cloud_states import compare
from check_native_cloud_lw import read, require


def check(archive, actual, which, *, report=False):
    root, start = {"74": (archive/"shared",164), "75": (archive/"repeat/tight-matched",279)}[which]
    baseline = read(root/"sequence.csv")
    current = read(actual/"sequence.csv")
    writer = None
    for i, (a,b) in enumerate(zip(baseline,current,strict=True), start+1):
        require(int(a["step"])==int(b["step"])==i, "Non-contiguous comparison")
        for field in ("time_s","time_lo_s","dt_s","mode","proposal_s","cap_s","next_s",
                      "gmres","accepted_newton","transfers","reuses","rejected_newton","rejected_error"):
            require(a[field]==b[field],f"Changed {field} at step {i}")
        ref,trial = (folder/f"trial-{i}.h5" for folder in (root,actual))
        # Compare the state including the angular history. The config
        # attribute differs deliberately and is checked independently.
        diffs = list(compare(ref,trial,matched_ir=True))
        if report:
            # Keep the exact check separate. This mode quantifies the
            # difference without imposing a post hoc tolerance.
            for row in diffs:
                if writer is None:
                    writer = csv.DictWriter(sys.stdout,fieldnames=["step",*row],lineterminator="\n")
                    writer.writeheader()
                writer.writerow(dict(step=i,**row))
            continue
        for group in ("state","meta","controller"):
            subprocess.run(["h5diff","-q",ref,trial,"/"+group],check=True)
        require(all(row["changed"]==0 for row in diffs), "Changed checkpoint data")
        require(a==b,"Different solver decisions or budget")
    require(len(current)>0,"Empty comparison")
    if report:
        return
    for field in ("gmres","transfers","rejected_newton","rejected_error"):
        print(field,sum(int(x[field]) for x in current))
    print(which,len(current),"identical states, clocks and step histories")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("actual",type=Path)
    parser.add_argument("which",choices=("74","75"))
    parser.add_argument("--report",action="store_true",
                        help="Require the same solver decisions and print field differences instead of testing identity")
    check(**vars(parser.parse_args()))
