"""Read the three trajectories and independent refinements of Run 110 step 1092."""
from pathlib import Path
import sys

from compare_cloud_states import read
from graded_crossing import write


def sample(label, path):
    _, clock, s = read(path, precise=True)
    if clock != (136594465467000., 0.):
        raise ValueError("Unmatched time")
    return dict(case=label, r119=s["r"][118], F119=s["F_1"][118],
                E118=s["E_1"][117], E119=s["E_1"][118], u56=s["u"][55],
                T56=s["T"][55], rho58=s["rho"][57])


def main(run111, run110, tight, coarse, fine, deep, newton, out):
    rows = [sample(label, root/"ck"/f"ck_{step:09d}.h5") for label, root, step in
            [("111", run111, 1026), ("110", run110, 1092), ("tight", tight, 1224)]]
    for root, bins in ((coarse, (2, 4)), (fine, (8, 16)), (deep, (32, 64))):
        if sample("110", root/"bins-1.h5") != rows[1]:
            raise ValueError("Control changed")
        for n in bins:
            rows.append(sample(f"bins-{n}", root/f"bins-{n}.h5"))
    for factor in ("0.1", "0.01"):
        rows.append(sample(f"newton-{factor}", newton/f"factor-{factor}.h5"))
    if len({r["r119"] for r in rows}) != 1:
        raise ValueError("Mismatched face")
    write(out, rows)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
