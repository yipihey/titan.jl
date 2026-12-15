"""Count local proposal reversals with the 5c940226 growth rule on saved states."""
import csv
from pathlib import Path
import sys

from check_step_growth import growth_bounds, rows


def summarize(folder, traces):
    limits = rows(folder/"limits.csv")
    observations = rows(folder/"solver.csv")
    assert len(limits) == len(observations)
    for k, (limit, row) in enumerate(zip(limits, observations, strict=True),1):
        assert int(limit["step"]) == int(row["step"]) == k
        assert float(limit["dt_s"]) == float(row["dt_s"])
    groups = {}
    for decision in growth_bounds(folder,traces=traces):
        k = decision["step"]
        change = float(limits[k-1]["dt_s"]) - float(limits[k-2]["dt_s"])
        out = decision["outgoing"]
        lo, hi = decision["min_change"], decision["max_change"]
        assert lo <= hi
        kind = ("shorter" if hi < 0 else "longer" if lo > 0 else
                "unchanged" if hi == lo == 0 else "uncertain")
        a = groups.setdefault(kind, dict(effect=kind, decisions=0, retried=0,
                                        stage_failures=0, time_errors=0,
                                        original_turns=0, min_turns=0, max_turns=0))
        a["decisions"] += 1
        failure = int(decision["next_newton_rejections"]) > 0
        error = int(decision["next_error_rejections"]) > 0
        a["retried"] += failure or error
        a["stage_failures"] += failure
        a["time_errors"] += error
        # A hold is not a reversal. Compare only the controller component.
        # An increase may also hit an unobserved physical ceiling.
        def turn(factor):
            return change*(factor-1) < 0
        a["original_turns"] += turn(out)
        a["min_turns"] += turn(out+lo) and turn(out+hi)
        a["max_turns"] += turn(out+lo) or turn(out+hi)
    return list(groups.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = summarize(Path(sys.argv[1]),list(map(Path,sys.argv[2:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
