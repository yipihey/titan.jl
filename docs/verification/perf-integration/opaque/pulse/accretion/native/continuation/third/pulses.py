"""Compare pulse shapes without cancellation between the rise and fall."""
import csv
from math import fsum
from pathlib import Path
import sys

sys.path.insert(0, "docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse")
from compare import at
from graded_crossing import write


def absolute_area(t, values):
    """Integrate |piecewise linear curve| exactly, splitting at zero."""
    def segment(a, b, dt):
        x, y = abs(a), abs(b)
        if a*b < 0:
            return dt * (x*x+y*y)/(2*(x+y))
        return dt * (x+y)/2
    return fsum(segment(a,b,v-u) for u,v,a,b in zip(t,t[1:],values,values[1:]))


def analyze(path):
    with path.open() as stream:
        curves = [{k:float(v) if k not in ("label","sha256") else v for k,v in row.items()}
                  for row in csv.DictReader(stream)]
    tracks = [[r for r in curves if r["label"] == name] for name in ("reference","screen")]
    t = sorted({r["seconds"] for r in curves})
    for field in curves[0]:
        if not field.startswith(("L","IR")):
            continue
        a,b = [[at(track,s,field) for s in t] for track in tracks]
        delta = [y-x for x,y in zip(a,b,strict=True)]
        i = max(range(len(t)),key=lambda j:abs(delta[j]))
        yield dict(field=field,time_max_diff_s=t[i],ref_Lsun=a[i],screen_Lsun=b[i],
                   abs_area_fraction=absolute_area(t,delta)/absolute_area(t,a))


if __name__=="__main__":
    assert absolute_area([0,3],[-1,2]) == 2.5
    assert absolute_area([0,1,3],[-1,0,2]) == 2.5
    folder = Path(sys.argv[1])
    write(folder/"pulses.csv",list(analyze(folder/"curves.csv")))
