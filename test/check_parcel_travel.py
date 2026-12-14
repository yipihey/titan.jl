"""Check the explorer's travel estimate at a fixed outer face, in half mixing lengths.

python3 -B test/check_parcel_travel.py ROOT PIN FIRST LAST FACE > travel.csv
"""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_prefix import clock, pinned_provenance
from force_window import saved_frames


def history(root,pin,first,last,face):
    pinned_provenance(root,pin,range(first,last+1))
    previous = None
    increments = []
    for step,t,frame in saved_frames(root,first,last,precise=True):
        k,hi,dt,lo = clock(root/"ck"/f"ck_{step:09d}.h5",precise=True)
        assert step==k and t==(hi,lo)
        grid = frame["logr_o"]
        assert 1<=face<len(grid)
        rate = frame["parcel_renewal"][face-1]
        assert math.isfinite(rate)
        time = Fraction(hi)+Fraction(lo)
        if previous is not None:
            old,prev,radii = previous
            assert time>old and grid==radii and float(time-old)==dt
            increments.append((abs(rate)+abs(prev))/2*dt)
        previous = time,rate,grid
        yield dict(step=step,face=face,rate_s=rate,travel=math.fsum(increments))


if __name__=="__main__":
    records = list(history(*map(Path,sys.argv[1:3]),*map(int,sys.argv[3:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
