"""Run from the science checkout with PYTHONPATH=scripts and h5diff on PATH."""
import csv
import hashlib
import math
from pathlib import Path
import subprocess
import sys

from compare_cloud_states import compare


def ck(root, step):
    return root / "ck" / f"ck_{step:09d}.h5"


def identical(a, b):
    for group in ("/state", "/controller", "/meta"):
        subprocess.run(["h5diff", a, b, group], check=True)


def rows(root, name):
    with (root / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def summarize(root):
    steps = rows(root, "solver")
    energy = rows(root, "conservation")
    stages = rows(root, "h2_stages")
    seq = list(range(5704, 5712))
    assert [int(r["step"]) for r in steps] == [int(r["step"]) for r in energy] == seq
    assert [(int(r["step"]),r["stage"]) for r in stages] == [
        (s,stage) for s in seq for stage in ("midpoint","endpoint")]
    assert float(steps[-1]["time_s"]) == 136594583828000 and float(steps[-1]["time_lo_s"]) == 0
    duration = math.fsum(float(r["dt_s"]) for r in steps)
    assert abs(duration - 161000) < 1e-9
    wall = math.fsum(float(r["wall_s"]) for r in steps)
    def total(name):
        return sum(int(r[name]) for r in steps)
    def peak(table, name):
        data = [abs(float(r[name])) for r in table]
        assert all(map(math.isfinite, data))
        return max(data)
    return dict(run=root.name, steps=len(steps), duration_s=duration, wall_s=wall,
                sim_per_wall=duration/wall, newton=total("newton"), gmres=total("gmres"),
                nonlinear_rejections=total("rejected_newton"), error_rejections=total("rejected_error"),
                transfers=total("h2_transfers"), max_relative=peak(stages,"relative"),
                max_thermal=peak(stages,"thermal"), max_rel_imbalance=peak(energy,"rel_imbalance"))


def write(path, data):
    with path.open("w") as f:
        w = csv.DictWriter(f,fieldnames=data[0],lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def main(original, trials, out):
    full, screened = (trials / name for name in ("archive_full","archive_screened"))
    assert hashlib.sha256(ck(original,5703).read_bytes()).hexdigest() == (
        "3a9e30f7da0f22331a23991b421c7f7ad5a6292d5d1fcebf0510d08b50115476")
    for s in range(5703,5711):
        identical(ck(original,s),ck(full,s))
    identical(ck(full,5703),ck(screened,5703))
    work = [summarize(root) for root in (full,screened)]
    endpoint = list(compare(ck(full,5711),ck(screened,5711),h2_opaque_core=True))
    write(out / "work.csv",work)
    write(out / "endpoint.csv",endpoint)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
