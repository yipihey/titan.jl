"""Compare coupled trials with the independently archived chemistry."""
import csv
from pathlib import Path
import sys
from check_hd_cycle import f32


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def check(folder):
    def index(path):
        pairs = list(rows(path))
        result = {r["step"]: r for r in pairs}
        assert len(pairs) == len(result)
        return result

    archived = index(folder.parent/"cycle.csv")
    ratios = index(folder/"thermal.csv")
    before = index(folder/"ctrl.csv")
    after = index(folder/"association.csv")
    assert before.keys() == after.keys() == {"186","195","210"}
    for model,data in (("ctrl",before),("association",after)):
        intervals = index(folder/(model+"-steps.csv"))
        for k,r in data.items():
            sample = archived[k]
            step = intervals[k]
            assert step["mode"]=="trbdf2" and r["accepted"]=="1"
            for key in ("time_s","time_lo_s"):
                assert r[key]==step[key]==sample[key]
            for key in ("T","rho"):
                assert r[key]==step[key]
            if model=="ctrl":
                assert r["T"]==sample["T"]
                for key in ("h2_three","h2_net","hd_net"):
                    assert f32(float(r[key]))==f32(float(sample[key]))
                assert f32(float(r["h2_exchange"]))==-f32(float(sample["exchange"]))
                assert f32(float(r["eos"]))==f32(float(ratios[k]["helmholtz"]))
            else:
                assert abs(float(r["h2_exchange"])) < abs(float(before[k]["h2_exchange"]))
    failure, = rows(folder/"reverse-incomplete.csv")
    assert failure["mode"] == "error_floor" and int(failure["rejected_error"]) > 0
    assert failure["from_s"] == failure["time_s"] and failure["from_lo_s"] == failure["time_lo_s"]
    print("Checked three exact clocks, control chemistry, trial endpoints and rejected switch")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(Path(sys.argv[1]))
