"""Reconstruct time rejection, gas checks and H₂ refresh costs in Run 102.

Use with the original 1761–1771 slice and test/formation_retries.jl.
The replay process starts cold, so compare transfers plus cache hits.
"""
from itertools import groupby
from math import isfinite, ulp
from pathlib import Path
import subprocess
import sys
import tomllib

from check_precision_retry import audit
from cloud_prefix import pinned_provenance
from cloud_retry_cost import GAMMA, C2
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import R_SUN
from compare_cloud_states import read
from compare_projection_window import records, save


def keyed(rows, field):
    index = {int(r[field]): r for r in rows}
    check(len(rows) == len(index), f"Duplicate {field}")
    return index


def verify_gas(rows, call, tol):
    check(rows[0]["phase"] == "held" and all(r["phase"] in ("trial", "second") for r in rows[1:]),
          "Missing held gas check or unknown correction")
    for r in rows:
        check(r["dt"] == call["dt"] and float(r["tol"]) == tol
              and r["combined"] in ("true", "false"), "Changed gas scale")
        power = float(r["temperature"])
        if r["combined"] == "true":
            # Julia accumulates the six groups in order.
            radiation = 0.
            for i in range(1, 7):
                radiation += float(r[f"E{i}"])
            power -= radiation
        ratio = abs(power) * float(r["dt"]) / (tol * float(r["energy"]))
        check(power == float(r["gas"]) and isfinite(ratio) and ratio == float(r["ratio"])
              and str(ratio <= 1).lower() == r["ok"], "Changed gas residual")


def stages(pin, folder, step, settings):
    def table(name):
        return list(records(folder / (name + ".csv")))

    def rows(name):
        return [r for r in records(pin / (name + ".csv")) if int(r["step"]) == step]

    event, = rows("solver")
    seq, = table("sequence")
    before, after = rows("radiation_midpoints")
    check(seq["proposal_s"] == before["dt_s"] and seq["dt_s"] == after["dt_s"]
          and seq["step"] == event["step"] and seq["gmres"] == event["gmres"]
          and seq["accepted_newton"] == event["newton"] and seq["err_est"] == event["error_estimate"]
          and seq["rejected_error"] == "1" and seq["rejected_newton"] == "0"
          and event["mode"] == "trbdf2", "Wrong replayed step")
    calls = table("returns")
    refresh = keyed(table("refreshes"), "call")
    checks = {}
    for k, entries in groupby(table("closures"), lambda r: int(r["call"])):
        check(k not in checks, "Unordered gas checks")
        checks[k] = list(entries)
    ids = list(range(1, len(calls) + 1))
    check([int(c["call"]) for c in calls] == list(checks) == ids and set(refresh) <= set(ids)
          and all(c["converged"] == "true" for c in calls), "Unexpected Newton history")
    # All four stages have one starting transfer followed by recorded refreshes.
    check(len(refresh) + 4 == int(event["h2_transfers"]) + int(event["h2_reuses"])
          == int(seq["transfers"]) + int(seq["reuses"]), "Missing line transfer")
    groups = [list(g) for _, g in groupby(calls, lambda r: (r["dt"], r["theta"]))]
    check(len(groups) == 4, "Expected two complete TR-BDF2 attempts")
    accepted = {r["stage"]: r for r in rows("h2_stages")}
    previous = 0
    for n, group in enumerate(groups):
        stage, fraction, theta = (("midpoint", GAMMA, 0.5), ("endpoint", C2, 1.))[n % 2]
        dt = float((before, after)[n // 2]["dt_s"])
        check(float(group[0]["dt"]) == dt * fraction and float(group[0]["theta"]) == theta,
              "Wrong stage clock")
        start = previous
        newton = no_refresh = no_refresh_gmres = corrected = 0
        repeated_newton = repeated_gmres = 0
        fields, held, missed = [], [], []
        for i, call in enumerate(group, 1):
            j = int(call["call"])
            gas = checks[j]
            verify_gas(gas, call, settings["newton_tol"])
            held.append(gas[0])
            newton += int(call["niters"])
            current = int(call["gmres"])
            check(current >= previous, "GMRES count went backwards")
            # The *next* call after a failed check repeats the field.
            # Count that work separately from calls ending without a refresh.
            if i > 1 and j - 1 not in refresh:
                repeated_newton += int(call["niters"])
                repeated_gmres += current - previous
            if j in refresh:
                r = refresh[j]
                check(r["dt"] == call["dt"] and r["theta"] == call["theta"]
                      and r["predicted"] == "false" and int(r["solves"]) == i
                      and int(r["gmres"]) == current - start and int(r["newton"]) == newton,
                      "Changed H₂ transfer or work")
                check(gas[-1]["ok"] == "true", "Refresh without successful gas check")
                corrected += gas[0]["ok"] == "false"
                fields.append(r)
            else:
                check(gas[0]["ok"] == "false", "Unexplained repeated gas solve")
                no_refresh += 1
                no_refresh_gmres += current - previous
                # Each candidate records the shell with the largest gas
                # defect. Rank the candidates by this maximum and then
                # identify its largest absolute radiation row.
                if len(gas) > 1:
                    best = min(gas[1:], key=lambda r: float(r["ratio"]))
                    if best["ok"] == "false" and best["combined"] == "true":
                        missed.append(max(range(1, 7), key=lambda g: abs(float(best[f"E{g}"]))))
            previous = current
        check(int(group[-1]["call"]) in refresh, "No closing transfer")
        for i, r in enumerate(fields):
            defect = max(float(r["relative"]), float(r["thermal"]))
            check((defect <= settings["h2_coupling_tol"]) == (i == len(fields) - 1),
                  "Inconsistent line closure")
        last = fields[-1]
        if n >= 2:
            actual = accepted[stage]
            for key in ("solves", "newton", "gmres", "relative", "thermal", "thermal_zone",
                        "held", "escaped"):
                check(last[key] == actual[key + ("_erg_s" if key in ("held", "escaped") else "")],
                      "Changed accepted H₂ " + key)
            check(actual["first_thermal"] == fields[0]["thermal"], "Changed initial H₂ defect")
        peak = max(held, key=lambda r: float(r["ratio"]))
        yield dict(step=step, accepted=int(n >= 2), dt_s=dt, stage=stage, solves=len(group),
                   newton=newton, gmres=previous-start, refreshes=len(fields),
                   without_refresh=no_refresh, gmres_without_refresh=no_refresh_gmres,
                   repeated_newton=repeated_newton, repeated_gmres=repeated_gmres,
                   corrected=corrected, failed_combined=len(missed), largest_group2=missed.count(2),
                   gas_ratio=peak["ratio"], gas_shell=peak["k"],
                   first_thermal=fields[0]["thermal"], thermal=last["thermal"],
                   thermal_shell=last["thermal_zone"], relative=last["relative"])
    check(previous == int(event["gmres"]), "Unattributed GMRES work")


def check_retry(dt, score, retry):
    # Match the error controller. Julia's inverse square root and Python's
    # power can round differently before the final multiplication.
    reduced = dt * min(0.7, max(0.2, 0.8 * score ** -0.5))
    check(abs(reduced - retry) <= 2 * ulp(reduced), "Changed error retry")


def attempts(folder, data):
    peaks = list(records(folder / "peaks.csv"))
    for i in (0, 1):
        a, b = data[2*i:2*i+2]
        block = {r["family"]: r for r in peaks if float(r["dt"]) == a["dt_s"]}
        top = max(block.values(), key=lambda r: float(r["value"]))
        if not i:
            check_retry(a["dt_s"], float(top["value"]), data[2]["dt_s"])
        yield dict(step=a["step"], accepted=i, dt_s=a["dt_s"], field=top["family"],
                   index=top["k"], component=top["component"], error=top["value"],
                   before=top["before"], mid=top["mid"], after=top["after"],
                   newton=a["newton"] + b["newton"], gmres=a["gmres"] + b["gmres"],
                   **{f"error_{key}": r["value"] for key, r in block.items() if key != "E"})


def motion(root):
    """Inspect the change of velocity donor at the fastest infall."""
    steps = range(1761, 1772)
    pinned_provenance(root, root / "pin/prefix.sha256", steps)
    diagnostics = list(records(root / "pin/diagnostics.csv"))
    for step, row in zip(steps, diagnostics, strict=True):
        _, clock, state = read(checkpoint(root, step), precise=True)
        r, u = state["r"], state["u"]
        check(float(row["step"]) == step and clock == (float(row["time_s"]), float(row["time_lo_s"]))
              and u[0] == r[0] == 0 and max(u[26:30]) < 0, "Wrong clock or infall stencil")
        # On this fixed grid the upwind velocity for a negative flux
        # comes from the outer face. Reconstruct the van Leer slope.
        def slope(j):
            a = (u[j]-u[j-1]) / (r[j]-r[j-1])
            b = (u[j+1]-u[j]) / (r[j+1]-r[j])
            return 2*a*b/(a+b) if a*b > 0 else 0.

        peak = u.index(min(u))
        yield dict(step=step, shock_rsun=row["R_accretion_shock"], fastest_face=peak+1,
                   fastest_rsun=r[peak]/R_SUN, u28_km_s=u[27]/1e5, u29_km_s=u[28]/1e5,
                   slope28_s_inv=slope(27), slope29_s_inv=slope(28),
                   T25_K=state["T"][24], T26_K=state["T"][25],
                   xHp25=state["x_chem_1"][24], xH2_26=state["x_chem_2"][25])


def run(root, traces, out, *, samples_only=False):
    cfg = tomllib.loads((root / "config.toml").read_text())["solver"]
    stages_out, attempts_out = [], []
    for step in (1762, 1763, 1770, 1771):
        path = traces / f"step{step}"
        audit(root, path / "peaks.csv")
        if not samples_only:
            subprocess.run(["h5diff", "-q", checkpoint(root, step), path / f"trial-{step}.h5"], check=True)
        group = list(stages(root / "pin", path, step, cfg))
        stages_out.extend(group)
        attempts_out.extend(attempts(path, group))
    track = list(motion(root))
    out.mkdir()
    save(out / "motion.csv", track)
    save(out / "stages.csv", stages_out)
    save(out / "attempts.csv", attempts_out)


if __name__ == "__main__":
    samples = sys.argv[1:2] == ["--samples-only"]
    run(*map(Path, sys.argv[2 if samples else 1:]), samples_only=samples)
