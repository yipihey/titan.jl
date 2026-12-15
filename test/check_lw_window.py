"""Reconcile the coupled LW checks, including the first rejected direction."""
from pathlib import Path
import sys

from check_lw_incoming import audit
from check_lw_moments import csv_rows, write_rows


def window(root, out):
    report = []
    for name, steps, options in (
        ("path", range(67,73), dict(stopped=(73,13,"infeasible_direction"))),
        ("replay", range(68,70), {}),
        ("predict", range(67,70), dict(predicted=True)),
    ):
        folder = root/name
        checks = audit(folder, **options)
        accepted = csv_rows(folder/"steps.csv")
        assert [int(r["step"]) for r in accepted] == list(steps)
        assert [int(r["step"]) for r in checks] == [k for k in steps for _ in range(2)]
        for r in checks:
            report.append(dict(branch=name, **r))
        if name == "path":
            original = accepted
            last = csv_rows(folder/"block.csv")[-1]
            assert last["iter"] == "0" and last["negative"] == "1" and last["node"] == "59"
            assert not any((folder/p).exists() for p in ("step-73.h5","checkpoint-73"))
        if name == "replay":
            assert accepted == original[1:3]
        if name == "predict":
            for k in ("time","time_lo","dt"):
                assert accepted[0][k] == original[0][k]
    write_rows(out, report)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Enable assertions and supply WINDOW OUTPUT")
    window(*map(Path, sys.argv[1:]))
