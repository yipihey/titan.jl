"""Reconcile successful and rejected LW candidates in a pulse test."""
from itertools import groupby
import math
from pathlib import Path
import sys
import tomllib

from check_lw_chain import rows, solve_block
from check_lw_moments import write_rows


def audit(path, solver):
    tol = solver["newton_tol"]
    assert tol == 1e-6  # also used in solve_block for the archived cloud
    material = rows(path/"material.csv")
    probes, cells = solve_block(path)
    results = rows(path/"verification.csv")
    tests = rows(path/"incoming.csv")
    directions = rows(path/"directions.csv")
    grouped = groupby(zip(results, tests, directions, strict=True), key=lambda x:x[0]["solve"])
    work, data = 0, []
    assert len(probes) == len(material) > 0
    assert [key for key, _ in groupby(m["theta"] for m in material)] == ["0.5", "1.0"]
    for i, (m, (solve, passes)) in enumerate(zip(material, grouped, strict=True), 1):
        step, theta = m["step"], m["theta"]
        assert step == "171" and solve == m["solve"] == str(i) and m["converged"] == "true"
        assert 0 < float(m["dt"]) < math.inf and int(m["niters"]) >= 1
        key = step, solve, "recorded"
        if theta == "1.0":
            start, _ = solve_block(path/f"initial-{solve}")
            assert list(start) == [key] and start[key]["status"] == "resolved"
        status, iterations = None, int(m["niters"])
        for j, (v, t, d) in enumerate(passes, 1):
            for r in (v,t,d):
                assert (r["step"],r["solve"],r["theta"]) == (step,solve,theta)
            assert m["niters"] == v["before"] and d["dt"] == m["dt"]
            assert 0 < float(d["beta"]) < math.inf and 0 < int(d["iterations"]) <= solver["gmres_max_iter"]
            assert 0 < float(d["rtol"]) <= solver["gmres_tol"]
            assert all(0 <= float(d[k]) <= float(d["rtol"]) for k in ("estimate","direct"))
            if j == 1:
                last, states, directory = probes, cells, path
                probe = (step, solve, "midpoint") if theta == "1.0" else key
            else:
                assert status != "resolved"
                directory = path/f"repeat-{solve}-{j}"
                last, states = solve_block(directory)
                probe = key
                assert list(last) == [probe]
            assert last[probe]["status"] == "resolved"
            recheck, checked = solve_block(directory/f"check-{solve}",0)
            status = recheck[key]["status"]
            assert v["status"] == status
            assert all(0 <= float(t[k]) < math.inf for k in ("norm","trueres","dmax"))
            peak = max(float(t[k]) for k in ("norm","trueres","dmax"))
            ok = t["admissible"] == "true" and peak <= tol
            assert float(t["tol"]) == tol and (t["ok"] == "true") == ok
            assert int(v["after"]) >= 1
            assert all(0 <= float(v[k]) <= tol for k in ("trueres", "dmax"))
            if ok:
                assert status == "resolved" and v["after"] == "1" and t["dmax"] == v["dmax"]
                assert float(v["trueres"]) == max(float(t[k]) for k in ("norm", "trueres"))
                for x,y in zip(states[probe],checked[key],strict=True):
                    assert all(x[k]==y[k] for k in x if k not in ("start","iter"))
            iterations += int(v["after"])
            data.append(dict(step=step, solve=solve, theta=theta, attempt=j,
                             updates=last[probe]["iter"], initial=peak, accepted=ok,
                             newton=v["after"], final=v["trueres"], status=status,
                             radiation_update=recheck[key]["delta"]))
        assert status == "resolved" and iterations <= solver["newton_max_iter"]
        work += iterations
    step, = rows(path/"steps.csv")
    restart, = rows(path/"restart.csv")
    assert step["step"] == restart["step"] == "171"
    assert work >= int(step["niters"])
    if int(restart["newton_rejections"])+int(restart["error_rejections"]) == 0:
        assert work == int(step["niters"])
    assert sum(int(r["iterations"]) for r in directions)+sum(
        int(r["gmres"]) for r in material) <= int(step["gmres"])
    return data


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        raise SystemExit("Enable assertions and supply CONFIG.toml ANGULAR CHECKS.csv")
    config, directory, output = map(Path, sys.argv[1:])
    write_rows(output, audit(directory, tomllib.loads(config.read_text())["solver"]))
