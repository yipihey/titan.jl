"""Verify LW candidates survive the full-system check and compare like clocks."""
from pathlib import Path
import sys

from check_lw_moments import csv_rows, validate_trial, write_rows
from check_stream_lw_stage import native


def audit(path, step=None, *, predicted=False, stopped=None):
    log = csv_rows(path/"incoming.csv")
    block = csv_rows(path/"shells.csv")
    checks = []
    attempts, updates = validate_trial(path, checks, predicted=predicted, stopped=stopped)
    assert attempts == len(log) > 0
    if step is not None:
        assert len(log) == 4 and all(int(r["step"]) == step for r in log)
    if stopped:
        assert (int(log[-1]["step"])+1,len(log)+1) == stopped[:2]
    if predicted:
        guesses = csv_rows(path/"guess.csv")
        initial = [r for r in block if r["iter"] == "0"]
        assert len(guesses) == 100*(attempts+int(stopped is not None))
        for g, c in zip(guesses, initial, strict=True):
            assert all(g[k] == c[k] for k in ("step","solve","k"))
            assert g["J_energy"] == c["E"] and g["H_flux"] == c["F"]
    assert updates == sum(int(r["corrections"]) for r in checks)
    for j, (r, end) in enumerate(zip(log, checks, strict=True), 1):
        assert r["step"] == end["step"] and r["solve"] == end["solve"] == str(j)
        assert end["status"] == "resolved" and r["ok"] == r["admissible"] == "true"
        assert max(float(r[c]) for c in ("norm", "trueres", "dmax")) <= float(r["tol"])
        before = [t for t in block if t["solve"] == str(j)][-100:]
        after = csv_rows(path/f"check-{j}"/"shells.csv")
        assert len(before) == len(after) == 100
        for a, b in zip(before, after, strict=True):
            assert all(a[c] == b[c] for c in a if c not in ("iter", "start"))
        end["dmax"] = r["dmax"]
        end["norm"] = r["norm"]
    return checks


def compare(path, baseline, k, ref):
    cfg, clock, data = native(path, k)
    other, target, x = native(baseline, k)
    assert cfg == other and clock == target and x["r"] == data["r"]

    def maximum(key, relative=False):
        return max(abs(a-b)/(abs(a) if relative else 1)
                   for a, b in zip(x[key], data[key], strict=True))

    def escape(folder):
        return float(next(r["escaped_erg"] for r in csv_rows(folder/"steps.csv")
                          if int(r["step"]) == k))

    return dict(step=k, reference=ref, T=maximum("T", True), rho=maximum("rho", True),
                xH2=maximum("x_chem_2"), LW=maximum("E_3"), flux=maximum("F_3"),
                central=data["E_3"][0], escape=escape(path)/escape(baseline)-1)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 5:
        raise SystemExit("Enable assertions and supply DIRECTORY MOMENTS SERIES OUT")
    root, moments, series, output = map(Path, sys.argv[1:])
    reports = audit(root/"cert93", 93) + audit(root/"cert127", 127)
    paired = [compare(root/"cert93", series, 93, "original"),
              compare(root/"cert127", moments/"iter127", 127, "iterate")]
    output.mkdir()
    write_rows(output/"checks.csv", reports)
    write_rows(output/"same_step.csv", paired)
