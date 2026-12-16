"""Reconstruct the dose and verify both local chemistry solves at every clock."""
import math
from pathlib import Path
import sys

from check_ion_trbdf2 import solved, numeric, indexed, save
from check_lw_dose import BASE, mixed_contract, response, snapshot, clock_after

EARLY = BASE / "transition/mixed/early292"


def pairs(series, folder):
    inputs = indexed(folder/"input.csv", "step", "k")
    stages = indexed(folder/"stages.csv", "step", "k", "phase")
    failed = indexed(folder/"failed.csv", "step", "k", "mode")
    source = indexed(EARLY/"ions/tables/species.csv", "step", "k")
    dose = indexed(EARLY/"dose/steps.csv", "step")
    _, contract = mixed_contract(200)
    previous = snapshot(series/"checkpoint-234", contract)
    for n in range(235, 293):
        current = snapshot(series/f"checkpoint-{n}", contract)
        assert current.state["r"] == previous.state["r"]
        weights = response(current, extrapolate=True)
        interval = dose[(str(n),)]
        dt = float(interval["dt"])
        assert clock_after((previous.time, previous.time_lo), dt) == (current.time, current.time_lo)
        peak = 0.
        for i, weight in enumerate(weights):
            key = str(n), str(i+1)
            base = numeric(inputs.pop(key))
            orig = numeric(source.pop(key))
            assert base["dt"] == dt and base["nH_tot"] == orig["nH_tot"]
            assert base["T"] == current.state["T"][i] == orig["T"]
            assert base["current"] == current.state["E_3"][i]
            assert base["lagged"] == previous.state["E_3"][i]
            direct = dt*weight*abs(base["current"]-base["lagged"])
            peak = max(peak, direct)
            results = []
            retries = 0
            for mode in ("current", "lagged"):
                idx = (*key, mode)
                fail = failed.pop(idx, None)
                if fail:
                    assert fail["row"] == "10" and fail["reason"] == "no descent"
                    retries += 1
                results.append(solved(stages.pop(idx), base))
            a, b = results
            yield dict(step=n, k=i+1, T=base["T"], retries=retries, direct=direct,
                       xH2=2*abs(a["nH2"]-b["nH2"])/base["nH_tot"],
                       relative=abs(a["nH2"]-b["nH2"])/a["nH2"],
                       xHD=abs(a["nHD"]-b["nHD"])/base["nD_tot"],
                       electrons=abs(a["ne"]-b["ne"])/base["nH_tot"])
        assert math.isclose(peak, float(interval["held"]), rel_tol=32*math.ulp(1.))
        previous = current
    assert not (inputs or stages or failed or source)


def summarize(data):
    for hot in (False, True):
        subset = [r for r in data if (r["T"] > 1e4) == hot]
        for name in ("direct", "xH2", "relative", "xHD", "electrons"):
            r = max(subset, key=lambda row: row[name])
            yield dict(hot=hot, pairs=len(subset), retries=sum(x["retries"] for x in subset),
                       measure=name, peak=r[name], step=r["step"], k=r["k"], T=r["T"])


def check_pulse(folder):
    pulse = folder/"pulse"
    base, = indexed(pulse/"input.csv", "step", "k").values()
    assert (base["step"], base["k"]) == ("170", "99")
    base = numeric(base)
    light = indexed(BASE/"through180/pulse/audit/pulse.csv", "mode", "k")["angular", "99"]
    assert base["lagged"] == float(light["initial"])
    assert base["current"] - base["lagged"] == float(light["injected"])
    assert base["dt"] == float(indexed(EARLY/"dose/pulse.csv", "zone")[("99",)]["dt"])
    phases = indexed(pulse/"stages.csv", "step", "k", "phase")
    lit, weak = (solved(phases.pop(("170", "99", m)), base) for m in ("current", "lagged"))
    assert not phases and not (pulse/"failed.csv").exists()
    reduction = 1-lit["nH2"]/weak["nH2"]
    assert reduction > 0
    return reduction


if __name__ == "__main__":
    series, folder, output = map(Path, sys.argv[1:])
    data = list(pairs(series, folder))
    assert len(data) == 5800
    print("Fractional H2 loss in pulse relative to lagged field", check_pulse(folder))
    save(output, list(summarize(data)))
