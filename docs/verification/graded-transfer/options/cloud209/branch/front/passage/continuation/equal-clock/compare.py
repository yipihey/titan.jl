"""Reproduce the first equal-clock comparison. Run with PYTHONPATH=scripts."""
import io
import sys
from pathlib import Path

from cloud_prefix import file_digest
from compare_cloud_states import compare, read as checkpoint
from graded_branch_report import measure, read, validate_history, window
from graded_crossing import write
from refinement_cost import remaining, stamp


def compare_pair(fine_run, coarse_run, out, *, target=136594465467000., starts=(954,954)):
    states, work, diagnostics = [], [], []
    out.mkdir()
    for (run, root, log, last), first in zip((fine_run, coarse_run), starts, strict=True):
        stream = io.StringIO(log.read_text())
        validate_history(root, stream, file_digest(root/"provenance.json"))
        rows = window(read(log), first+1, last)
        cost = measure(rows, read(root/"h2_stages.csv"), read(root/"conservation.csv"), first+1, last)
        path = root/"ck"/f"ck_{last:09d}.h5"
        _, end, state = checkpoint(path, precise=True)
        _, start, _ = checkpoint(root/"ck"/f"ck_{first:09d}.h5", precise=True)
        if not states:
            origin = start
        if start != origin or end != (target, 0.) or remaining(start, end) != cost["physical_s"]:
            raise ValueError("Clock mismatch")
        diag, = (r for r in read(root/"diagnostics.csv") if float(r["step"]) == last)
        if stamp(diag, "time") != end or stamp(rows[-1], "time") != end:
            raise ValueError("Unmatched endpoint")
        work.append(dict(run=run, **cost, sha256=file_digest(path)))
        states.append((path, state))
        diagnostics.append(dict(run=run, **diag))
        write(out/f"observer{run}.csv", rows)
    (fine, a), (coarse, b) = states
    write(out/"state.csv", list(compare(coarse, fine, refine_time=True)))
    write(out/"work.csv", work)
    write(out/"diagnostics.csv", diagnostics)
    if a["r"] != b["r"]:
        raise ValueError("Different grids")
    profiles = []
    for i, r in enumerate(a["r"][1:]):
        row = dict(shell=i+1, r_out=r)
        for run, s in [(fine_run[0], a), (coarse_run[0], b)]:
            for key in ("rho", "T", "x_chem_2"):
                row[f"{key}_{run}"] = s[key][i]
            row[f"w_outer_{run}"] = s["w"][i+1]
            row[f"u_outer_{run}"] = s["u"][i+1]
        profiles.append(row)
    write(out/"profiles.csv", profiles)


def main(parent, branch, log110, log111, out, tight=None, tight_log=None):
    if (tight is None) != (tight_log is None):
        raise ValueError("Specify both the tight run and its allocation history")
    reference = (110, parent, log110, 1092)
    compare_pair(reference, (111, branch, log111, 1026), out)
    if tight is not None:
        compare_pair(("tight", tight, tight_log, 1224), reference, out/"tight")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
