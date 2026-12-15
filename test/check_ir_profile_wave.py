"""Compare old ray reconstructions on prescribed waves and the actual shell spacing."""
from pathlib import Path
import sys

from check_ir_propagation import wave
from check_radiation_trace import rows, save


def profiles():
    yield "constant",{}
    yield "balanced",dict(balanced=True)
    yield "shape",dict(kind="shape")
    yield "fit",dict(kind="fit")
    yield "fit_old_boundary",dict(kind="fit",history=True)


def graded(data):
    # Radii of the 25 faces bounding shells 30 through 53.
    r=[float(x["r"]) for x in rows(data) if x["id"]=="1" and 29<=int(x["k"])<=53]
    assert len(r)==25
    return [(x-r[0])/(r[-1]-r[0]) for x in r]


def compare(data):
    mesh=graded(data)
    for i in range(5):
        factor=2**i
        for grid,edges in [("uniform",None),("graded",[x+(y-x)*m/factor
                for x,y in zip(mesh[:-1],mesh[1:],strict=True) for m in range(factor)]+[1.])]:
            cells=8*factor if edges is None else len(edges)-1
            for steps in (8*factor,32*factor):
                for method,options in profiles():
                    result=wave(cells,steps,edges=edges,**options)
                    result.pop("balanced")
                    yield dict(grid=grid,method=method,**result)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise RuntimeError("Expected FACES NEW_CSV with assertions")
    save(Path(sys.argv[2]),list(compare(Path(sys.argv[1]))))
