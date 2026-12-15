"""Verify a change of starting iterate on the same recorded LW equations."""
from pathlib import Path
import sys

from check_lw_moments import close, write_rows
from check_stream_lw_blocks import check, rows


def selected(path, step, solve=None):
    return [r for r in rows(path) if int(r["step"]) == step and
            (solve is None or int(r["solve"]) == solve)]


def offline(directory, moments, source):
    trial = directory/source
    results = []
    for step, solve in [(67,1), (67,2), (93,2), (93,4)]:
        case = f"{step}-{solve}"
        log, _, solved = check(trial/case, None, 1e-6, "Val{:response}()")
        key = (str(step), str(solve), "recorded")
        final = solved[key]
        first = rows(trial/case/"shells.csv")[:100]
        seeds = selected(trial/"guess.csv", step, solve)
        trace = selected(moments.parent/"trace"/str(step)/"lw.csv", step)
        previous = [r for r in trace if r["theta"]=="0.5"]
        baseline = selected(moments/"baseline"/"endpoints.csv", step)
        angular = selected(moments/"baseline"/"balance.csv", step, solve)
        summary, = selected(trial/"result.csv", step, solve)
        tr = summary["theta"] == "0.5"
        assert summary["status"] == "resolved" and summary["iter"] == log[-1]["iter"]
        assert len(seeds) == len(previous) == 100
        energies = []
        for j, (s, prev, old, a, b, end) in enumerate(
                zip(seeds, previous, baseline, angular, first, final, strict=True), 1):
            assert int(s["k"]) == int(a["k"]) == j
            # The starting point for BDF is the recorded TR state.
            close(float(s["start"]), float(prev["E"]), float(old["start"]))
            shift = float(old["start"]) if tr and j<100 else 0
            assert float(b["E"]) == float(s["J_energy"]) + shift
            assert b["F"] == s["H_flux"]
            assert abs(float(s["h"])) <= 1 and float(s["h"])*float(s["H_flux"]) >= 0
            if tr:
                assert s["h"] == a["consistent" if source == "matched" else "h"]
            energies.append(float(end["E"])-shift)
        assert int(summary["nonpositive"]) == sum(e<=0 for e in energies)
        assert float(summary["central"]) == energies[0]
        assert [k for k,e in enumerate(energies,1) if e<=0] == (
            [1] if source=="original" and step==93 and tr else [])
        if source == "matched":
            # Keep the same split angular derivative on both sides. The
            # earlier direct-AD trial gives an independent outcome check.
            folder = directory/"control"/case
            control, _, resolved = check(folder, None, 1e-6, "Val{:response}()")
            direct = rows(moments/"moment"/case/"block.csv")
            assert control[-1]["status"] == direct[-1]["status"]
            starts = rows(folder/"shells.csv")[:100]
            for j, (cell, old, prev) in enumerate(zip(starts, baseline, previous, strict=True), 1):
                shift = float(old["start"]) if tr and j<100 else 0
                assert float(cell["E"]) == float(prev["E"]) + shift
                assert cell["F"] == prev["flux"]
            prior = [float(r["E"]) - (float(old["start"]) if tr and j<100 else 0)
                     for j, (r, old) in enumerate(zip(resolved.get(key, []), baseline), 1)]
        elif tr:
            control = rows(moments/"baseline"/str(step)/"block.csv")
            prior = [float(r["E"]) for r in baseline]
        else:
            control = [r for r in selected(moments.parent/"split"/"block.csv", step, solve)
                       if r["start"] == "midpoint"]
            prior = [float(r["E"]) for r in selected(moments.parent/"split"/"shells.csv",step,solve)
                     if r["start"] == "midpoint" and r["iter"] == control[-1]["iter"]]
        difference = None
        if control[-1]["status"] == "resolved":
            difference = max(abs(a-b) for a,b in zip(energies, prior, strict=True))/max(map(abs,prior))
            assert difference <= 1e-6
        results.append(dict(step=step, solve=solve, source=source, control=control[-1]["status"],
                            previous_updates=control[-1]["iter"], updates=summary["iter"],
                            previous_delta=control[0]["delta"], delta=log[0]["delta"],
                            gap=log[-1]["gap"], central=energies[0], nonpositive=summary["nonpositive"],
                            over_peak=difference))
    return results


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        raise SystemExit("Enable assertions and supply DIRECTORY MOMENTS OUTPUT")
    path, moments, output = map(Path, sys.argv[1:])
    write_rows(output, offline(path,moments,"original") + offline(path,moments,"matched"))
