"""Compare checked full, half, and quarter steps without interpolating states."""
import math
from pathlib import Path
import sys

from check_ir_coupled import rows, save


def measured(row):
    return float(row["time"]),float(row["low"])


def compare(cases):
    if not cases[0] or [len(x) for x in cases]!=[len(cases[0])*n for n in (1,2,4)]:
        raise ValueError("Need three complete time histories")
    elapsed=[]
    for j,coarse in enumerate(cases[0]):
        interval=float(coarse["dt"])
        elapsed.append(interval)
        triples=[]
        for parts,series in zip((1,2,4),cases,strict=True):
            block=series[j*parts:(j+1)*parts]
            assert all(float(r["dt"])==interval/parts for r in block)
            assert measured(block[-1])==measured(coarse)
            if parts==4:
                assert measured(block[1])==measured(cases[1][2*j])
            # A secant across the same time interval, never the last
            # substep's derivative compared against a longer secant.
            rate=math.fsum(float(r["du"]) for r in block)/parts
            triples.append(dict(block[-1],du=rate))
        for field in ("u","du","rho","T","h2","T14","h2_14","u14","E5_14"):
            a,b,c=(float(r[field]) for r in triples)
            x,y=a-b,b-c
            order=math.log2(abs(x/y)) if x and y else None
            yield dict(step=coarse["step"],elapsed=math.fsum(elapsed),field=field,
                       full=a,half=b,quarter=c,coarse_delta=x,fine_delta=y,order=order)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected CHECK_1 CHECK_2 CHECK_4 NEW_CSV")
    cases=[rows(Path(x)/"collapse.csv") for x in sys.argv[1:4]]
    save(Path(sys.argv[4]),list(compare(cases)))
