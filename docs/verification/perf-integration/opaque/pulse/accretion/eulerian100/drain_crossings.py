"""Locate mechanical loss crossings in Run 110, checking both bounding checkpoints."""
import csv
from pathlib import Path
import sys

from compare import rows
from drain import evaluate
from force_window import saved_frames
from profiles import checkpoint, MSUN, RSUN


def approximate(f):
    u = [0.]
    for v in f["u"]:
        u.append(2e5*v-u[-1])
    m = [0.] + [MSUN*10**x for x in f["logm_o"]]
    r = [0.] + [RSUN*10**x for x in f["logr_o"]]
    return m,r,u,[10**x for x in f["logrho"]],[10**x for x in f["logT"]]


def scan(root, start, end):
    diag = {int(float(r["step"])):r for r in rows(root/"diagnostics.csv")}
    previous = {}
    for step,time,f in saved_frames(root,start,end):
        if float(diag[step]["time_s"]) != time:
            raise ValueError("frame time mismatch")
        data = approximate(f)
        data64 = None
        for j in (143,144):
            est = next(evaluate(data,f,step,[j]))[-1]
            # Use the display test's 0.1% error scale only to find candidates.
            if abs(est-1)<.001 or (j in previous and (previous[j][-1]>1)!=(est>1)):
                if data64 is None:
                    data64 = checkpoint(root,step,209,("m","r","u","rho","T"))[1]
                now = next(evaluate(data64,f,step,[j]))
                est = now[-1]
                if j not in previous or (previous[j][-1]>1)==(est>1):
                    previous[j] = f,est
                    continue
                before = next(evaluate(checkpoint(root,step-1,209,("m","r","u","rho","T"))[1],
                                       previous[j][0],step-1,[j]))
                if (before[-1]>1)==(now[-1]>1):
                    raise ValueError("unconfirmed crossing")
                yield [j+1, step-1,step,before[-1],now[-1],now[2],float(diag[step]["M_surface"]),
                       time,float(diag[step]["dt_s"])]
            previous[j] = f,est


if __name__=="__main__":
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("zone left right ratio_left ratio_right T_right_K M_surface_Msun time_s dt_s".split())
    writer.writerows(scan(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])))
