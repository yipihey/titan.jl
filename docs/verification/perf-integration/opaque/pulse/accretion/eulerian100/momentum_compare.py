"""Change only the momentum reconstruction on a frozen Run 110 snapshot."""
import csv
from pathlib import Path
import sys

from cold import terms
from drain import evaluate
from force_window import saved_frames
from profiles import checkpoint, RSUN


def compare(root,step):
    _,data = checkpoint(root,step,209,("m","r","u","rho","T"))
    frame = next(saved_frames(root,step,step))[2]
    speeds = [0.]
    for mean in frame["u"]:
        speeds.append(2*mean-speeds[-1])
    # Mass enters only the gravity term. Reconstruct geometry and speeds
    # from exactly the same compressed inputs used for browser kinetic work.
    rounded = (data[0],[0.]+[RSUN*10**x for x in frame["logr_o"]],
               [v*1e5 for v in speeds],[10**x for x in frame["logrho"]])
    for row in evaluate(data,frame,step,[132,*range(141,147)]):
        _,zone,T,g,kin,v,c,ratio = row
        alt = terms(data[:4],zone-1,limited=True)[1]
        yield step,zone,T,kin,alt,ratio,-(g+alt)/c,terms(rounded,zone-1,limited=True)[1]


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    if sys.argv[1:]==["--freefall"]:
        from spacing import H, measure
        writer.writerow("case refinement gravity kinetic limited_kinetic combined limited_combined".split())
        for case in ("jump","delayed","ramp","fine"):
            for n in (1,2,4,8,16):
                g,k,total = measure(case,n,H)[-3:]
                _,alt,combined = measure(case,n,H,limited=True)[-3:]
                writer.writerow([case,n,g,k,alt,total,combined])
        sys.exit()
    writer.writerow("step zone T_K kinetic limited_kinetic drain limited_drain limited_frame".split())
    for step in map(int,sys.argv[2:]):
        writer.writerows(compare(Path(sys.argv[1]),step))
