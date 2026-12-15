"""Integrate shell gas residuals from two accepted Run 66 stage snapshots."""
import math
from pathlib import Path
import sys

from check_radiation_trace import B, C2, GAMMA, rows, save


def check_sum(terms, reported):
    # Two summation orders, plus one multiply and one divide per shell.
    # Scale by gross work so cancellation cannot tighten the roundoff test.
    gross = math.fsum(map(abs, terms))
    assert math.isfinite(gross) and math.isfinite(reported)
    assert abs(math.fsum(terms)-reported) <= (2*len(terms)+4)*math.ulp(1.)*gross


def work(directory, checked, energy):
    step, mode = checked["step"], checked["mode"]
    s, = rows(directory/"steps.csv")
    assert all(checked[k] == s[k] for k in ("step", "time", "time_lo"))
    escape = float(s["escaped_erg"])
    assert escape == float(checked["escaped"]) > 0
    stages = rows(directory/"stages.csv")[-2:]
    gas = rows(directory/"gas.csv")
    output = dict(step=step, mode=mode, dt_s=s["dt"], signed_erg=checked["signed"])
    selected = [r for r in energy if r["retained"] == "true"
                and r["step"] == step and r["mode"] == mode]
    for a, e, part, duration, weight, theta in zip(
            stages, selected, ("tr", "bdf"), (GAMMA, C2), (1+B, 1.), (.5, 1.), strict=True):
        assert a["step"] == step and a["solve"] == e["solve"]
        assert a["converged"] == "true" and int(a["thermalized"]) == 0
        assert float(a["theta"]) == theta == float(e["theta"])
        dt = float(a["dt"])
        assert dt == duration*float(s["dt"])
        shells = [r for r in gas if r["solve"] == a["solve"]]
        assert [int(r["zone"]) for r in shells] == list(range(1,101))
        assert all(r["step"] == step and float(r["scale"]) > 0 for r in shells)
        held = [float(r["row"])*dt for r in shells]
        change = [float(r["scale"])*float(r["change"]) for r in shells]
        local = [abs(value)/float(r["scale"]) for r, value in zip(shells,held,strict=True)]
        assert max(local) == float(e["held_peak"]) == float(a["ratio"])
        assert local.index(max(local))+1 == int(a["node"])
        check_sum(held, float(e["held_erg"]))
        check_sum(held+change, float(e["fresh_erg"]))
        peak = max(range(len(held)), key=lambda k: abs(held[k]))
        assert peak+1 == int(a["peak"]) and held[peak] == float(a["peak_erg"])
        output.update({part+"_gas_erg": weight*math.fsum(held),
                       part+"_abs_gas_erg": weight*math.fsum(map(abs, held)),
                       part+"_acoustic_shell": a["node"],
                       part+"_acoustic_fraction": a["ratio"],
                       part+"_peak_shell": peak+1,
                       part+"_peak_erg": weight*held[peak],
                       part+"_line_change_erg": weight*math.fsum(change)})
    net = math.fsum(output[p+k] for p in ("tr","bdf") for k in ("_gas_erg","_line_change_erg"))
    residual = float(checked["signed"])-net
    output.update(fresh_gas_erg=net, remainder_erg=residual, escape_erg=escape,
                  signed_over_escape=float(checked["signed"])/escape,
                  remainder_over_escape=residual/escape)
    return output


def audit(trial, audit_dir, out):
    energy = rows(audit_dir/"energy.csv")
    checked = rows(audit_dir/"checked.csv")
    data = []
    for folder in sorted(trial.glob("[0-9]*"), key=lambda f: int(f.name)):
        for directory in sorted(folder.iterdir()):
            if not directory.is_dir():
                continue
            row, = (r for r in checked if (r["step"],r["mode"]) == (folder.name,directory.name))
            data.append(work(directory, row, energy))
    assert data
    save(out, data)


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
