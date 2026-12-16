"""Count matrix reuse by the largest residual immediately before a correction."""
from collections import Counter
import csv
from itertools import groupby
from pathlib import Path
import sys

from check_ion_clock import save
from check_ion_radhydro import TOL, table


def leading(root, name):
    counts = Counter()
    run = root / name
    steps = sorted(run.glob("step-*"), key=lambda p: int(p.name[5:]))
    assert steps and not any(run.glob("rejected-*"))
    for n, step in enumerate(steps, 1):
        assert step.name == f"step-{n}"
        with (step / "linear.csv").open() as handle:
            linear = iter(csv.DictReader(handle))
            for _, observations in groupby(table(step, "newton"), key=lambda r: r["pass"]):
                *updates, stop = observations
                assert stop["score"] <= TOL
                for j, state in enumerate(updates):
                    log = next(linear)
                    assert all(float(log[k]) == state[k] for k in ("n", "i", "N", "dt", "pass", "iter"))
                    assert state["score"] > TOL and j == state["iter"]
                    row = int(state["row"])
                    assert 1 <= row <= 18 and state["row"] == row
                    reused = log["reused"] == "true"
                    assert not reused or 12 <= row <= 17
                    counts[row, "corrections"] += 1
                    counts[row, "last"] += j + 1 == len(updates)
                    counts[row, "reused"] += reused
                    counts[row, "retry"] += log["retry"] == "true"
                    alone = row == 14 and max(state["force"], state["other"]) <= TOL
                    counts[row, "lw_alone"] += alone
                    counts[row, "lw_alone_le_1e_minus_6"] += alone and state["score"] <= 1e-6
            assert next(linear, None) is None
    for row in sorted({i for i, _ in counts}):
        yield dict(case=name, row=row, **{key: counts[i, key] for i, key in counts if i == row})


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Expected ARCHIVE_ROOT NEW_CSV")
    cases = ("dark", "near-dark", "bright", "held", "near", "adaptive", "guarded")
    save(Path(sys.argv[2]), [r for name in cases for r in leading(Path(sys.argv[1]), name)])
