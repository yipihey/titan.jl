"""Rebuild Run 57 radiation budgets from the last accepted Newton rows and post-solve snapshots."""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_cloud_states import read, shell_volume
from verification_csv import rows

GAMMA = 2 - math.sqrt(2)
B = (1-GAMMA)**2 / (GAMMA * (2-GAMMA))
C2 = (1-GAMMA) / (2-GAMMA)
NG = 6


def save(path, records):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def check_stage(directory, part, dt, tol):
    tr = part == "tr"
    raw = rows(directory / (part + ".csv"))
    _, _, state = read(directory / ("tr-stage-only.h5" if tr else "bins-1.h5"))
    assert len(raw) == len(state["E"]) == NG * len(state["T"])
    data = []
    for i, row in enumerate(raw):
        k, g = divmod(i, NG)
        assert (int(row["shell"]), int(row["group"])) == (k+1, g+1)
        assert all(row[key] == raw[0][key] for key in
                   ("theta", "dt", "iteration", "tol", "cap", "tr", "reason"))
        assert row["thermal"] in ("true", "false") and row["mask"] in ("true", "false")
        r = {key: float(value) for key, value in row.items() if key not in ("thermal", "mask", "reason")}
        assert all(map(math.isfinite, r.values()))
        assert r["theta"] == (0.5 if tr else 1.) and r["dt"] == dt * (GAMMA if tr else C2)
        assert r["tol"] == tol and 0 <= r["tr"] <= r["cap"]
        assert r["coefficient"] * r["energy"] == r["absorb"] and r["mass"] > 0
        assert r["scale"] >= 0 and 0 <= r["weight"] <= 1
        # The Newton weight uses the full stage state even for a midpoint residual.
        if not g:
            total = 0.
            for x in state["E"][i:i+NG]:
                total += x
        energy = state["E"][i]
        if row["reason"] != "fallback":
            assert r["weight"] == energy / max(energy, 1e-10*max(total, 1e-30))
        for field, metric in (("newton", "merit"), ("reported", "snapshot_merit")):
            scale = r["scale"] or 1.
            assert r[metric] == r["weight"] * abs(r[field]) / scale
            if field == "newton":
                assert abs(r[field]) / scale * r["weight"] <= r["tr"]
        data.append(dict(r, thermal=row["thermal"] == "true", mask=row["mask"] == "true",
                         stage_energy=energy))
    h = data[0]["dt"] * (1+B if tr else 1.)
    summary = {key: raw[0][key] for key in ("iteration", "reason", "cap", "tr")}
    summary.update(max_merit=max(r["merit"] for r in data),
                   max_reported_merit=max(r["snapshot_merit"] for r in data),
                   different=sum(r["newton"] != r["reported"] for r in data),
                   change_erg=math.fsum(abs(r["newton"]-r["reported"])*h for r in data),
                   masked=sum(r["mask"] for r in data), downweighted=sum(r["weight"] < 1 for r in data),
                   thermal_shells=sum(r["thermal"] for r in data[::NG]))
    for field in ("newton", "reported"):
        gross = math.fsum(h*abs(r[field]) for r in data)
        summary[field+"_erg"] = gross
        summary[field+"_thermal_erg"] = math.fsum(h*abs(r[field]) for r in data if r["thermal"])
    return data, h, summary, state


def budget(stages, field):
    (mid, h1, _, _), (end, h2, _, state) = stages
    return integrated_budget(state, [(h1*m[field],h2*e[field])
                                     for m,e in zip(mid,end,strict=True)])


def integrated_budget(state, pairs):
    """Sum signed TR and BDF contributions (erg) in solver shell/group order."""
    if len(pairs)!=len(state["E"]) or len(pairs)!=NG*(len(state["r"])-1):
        raise ValueError("Inconsistent group count")
    signed = absolute = 0.
    peak = None
    for k, (ri, ro) in enumerate(zip(state["r"][:-1], state["r"][1:], strict=True)):
        energy = gross = largest = 0.
        for g in range(NG):
            i = k*NG + g
            energy += state["E"][i]
            a, b = pairs[i]
            if i == 0:
                centre = a+b
            signed += a+b
            size = abs(a)+abs(b)
            gross += size
            if size > largest:
                largest, group = size, g+1
        absolute += gross
        energy *= shell_volume(ri, ro)
        if peak is None or gross/energy > peak["relative"]:
            peak = dict(shell=k+1, group=group, relative=gross/energy, gross_erg=gross, energy_erg=energy)
    return dict(centre_group1_erg=centre, signed_erg=signed, absolute_erg=absolute, **peak)


def fixed_slope(r, state):
    assert r["group"] > 1
    k = int(r["shell"])-1
    volume = shell_volume(*state["r"][k:k+2])
    return volume/r["dt"] + r["theta"] * r["mass"] * r["coefficient"]


def fixed_group(r, state, h):
    """Vary only storage and absorption of a non-IR group on the fixed grid."""
    slope = fixed_slope(r,state)
    correction = -r["reported"]/slope
    return dict(stage_energy=r["stage_energy"], frozen_delta=correction,
                frozen_root=r["stage_energy"]+correction,
                residual_at_zero_erg=h*(r["reported"]-slope*r["stage_energy"]),
                residual_erg=h*r["reported"], absorption_erg=h*r["mass"]*r["absorb"])


def conditioning(data, state, h):
    """Sum absolute energy-density corrections per shell before normalizing."""
    negative = []
    ratios = []
    for start in range(0, len(data), NG):
        group = data[start:start+NG]
        frozen = [fixed_group(row, state, h) for row in group[1:]]
        negative.extend(f for f in frozen if f["frozen_root"] < 0)
        ratios.append(math.fsum(abs(f["frozen_delta"]) for f in frozen) /
                      math.fsum(r["stage_energy"] for r in group))
    return dict(negative_roots=len(negative),
                positive_constraint_erg=math.fsum(f["residual_at_zero_erg"] for f in negative),
                largest_correction_fraction=max(ratios), correction_shell=ratios.index(max(ratios))+1)


def compare_ledger(ledger, step, part, data, h, state):
    """Reconstruct the same continuum rows without the held H₂ field."""
    cells = [r for r in rows(ledger/"cells.csv") if r["step"] == step]
    scales = [r for r in rows(ledger/"acoustic.csv") if r["step"] == step]
    assert len(cells) == len(data) == NG*len(scales)
    results = []
    for i, (cell, r) in enumerate(zip(cells, data, strict=True)):
        k, g = divmod(i, NG)
        scale = scales[k]
        assert int(cell["k"]) == int(scale["k"]) == k+1 and int(cell["g"]) == g+1
        assert h*r["reported"] == float(cell[part])
        assert float(scale[part+"_mass"]) == r["mass"]
        if not g:
            cs = float(scale[part+"_cs"])
            assert 0 < cs < math.inf
            energy = r["mass"] * cs**2
            gross = math.fsum(h*abs(x["reported"]) for x in data[i:i+NG])
            floor = math.fsum(max(0., fixed_group(x, state, h)["residual_at_zero_erg"])
                              for x in data[i+1:i+NG])
            results.append(dict(step=step, part=part, shell=k+1, energy_erg=energy,
                                gross_erg=gross, gross_fraction=gross/energy,
                                frozen_positive_erg=floor, frozen_fraction=floor/energy))
    return max(results, key=lambda r: r["gross_fraction"])


def main(root, reference, ledger, out, *steps):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    budgets = {r["step"]: r for r in rows(reference)}
    summaries, peaks, totals, thermal = [], [], [], []
    for step in steps:
        original = budgets[step]
        dt = float(original["dt_s"])
        for label, factor in (("control", 1.), ("tenth", .1), ("hundredth", .01)):
            directory = root / label / step
            result, = rows(directory / "resolution.csv")
            saved, = rows(directory / "radiation.csv")
            info, = rows(directory / "substeps.csv")
            assert saved["step"] == result["step"] == step and result["accepted"] == "1"
            assert float(saved["dt_s"]) == float(info["dt_used"]) == dt and info["mode"] == "trbdf2"
            if factor == 1:
                control = result
                assert all(float(saved[key]) == float(value) for key, value in original.items())
            assert all(result[key] == control[key] for key in ("time_s", "time_lo_s"))
            tol = 1e-6 * factor
            stages = [check_stage(directory, part, dt, tol) for part in ("tr", "bdf")]
            reported = budget(stages, "reported")
            newton = budget(stages, "newton")
            assert all(value == float(saved[key]) for key, value in reported.items())
            meta = dict(step=step, tol=tol)
            totals.append(dict(meta, dt_s=dt, niters=info["niters"], gmres=info["gmres"],
                               rejected_error=info["rejected_error"], rejected_newton=info["rejected_newton"],
                               **{key: result[key] for key in ("T", "rho", "xH2", "escaped_erg", "imbalance_erg",
                                                               "delta_rho_max", "delta_T_max", "delta_xH2_max")},
                               newton_signed_erg=newton["signed_erg"], newton_absolute_erg=newton["absolute_erg"],
                               **reported))
            for part, (data, h, summary, state) in zip(("tr", "bdf"), stages, strict=True):
                if factor == 1:
                    thermal.append(compare_ledger(ledger, step, part, data, h, state))
                summaries.append(dict(meta, part=part, **summary, **conditioning(data, state, h)))
                # Compare the same shell and group even when the maximum moves.
                i = (int(original["shell"])-1)*NG + int(original["group"])-1
                row = data[i]
                peaks.append(dict(meta, part=part, h_s=h,
                                  **fixed_group(row, state, h),
                                  **{k: row[k] for k in ("shell", "group", "thermal", "mask", "scale", "weight",
                                                         "newton", "reported", "merit", "snapshot_merit", "mass",
                                                         "energy", "coefficient", "absorb", "emit")}))
    out.mkdir()
    for name, records in (("stages", summaries), ("peaks", peaks), ("totals", totals), ("thermal", thermal)):
        save(out / (name + ".csv"), records)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:5]), *sys.argv[5:])
