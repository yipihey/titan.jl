"""Cross-check the exact-clock replays with the independent saved-state audit."""
import csv
import math
from pathlib import Path
import sys


def rows(name):
    with name.open() as f:
        yield from csv.DictReader(f)


def check(directory):
    groups = {(r["step"],r["face"]):r for r in rows(directory/"groups.csv") if r["group"]=="1"}
    samples = list(rows(directory/"stage-forces.csv"))
    targets = ("229","240","244","251")
    assert [(r["step"],r["point"],int(r["face"])) for r in samples] == [
        (step,point,i) for step in targets for point in ("tr","bdf") for i in range(1,25)]
    for row in samples:
        if row["point"]=="bdf":
            ref = groups[row["step"],row["face"]]
            for key in ("gradient","force","opacity"):
                assert row[key]==ref[key],(row["step"],row["face"],key)
            assert row["comoving"]==ref["flux"]
        if row["step"]=="240" and row["face"]=="13":
            assert math.isclose(float(row["lab"]),float(row["jump"]),rel_tol=8*sys.float_info.epsilon)
            assert float(row["force"])>abs(float(row["gravity"]))
    print("Verified 96 face endpoints and both opaque source jumps at face 13")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(Path(sys.argv[1]))
