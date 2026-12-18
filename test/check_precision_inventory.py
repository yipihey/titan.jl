"""Check energy and isotope normalization using the same eight Run 99 clocks."""
from fractions import Fraction
from math import fsum, ulp
from pathlib import Path
import sys
import tomllib

from check_precision_span1495 import cost
from check_precision_defect import (checkpoint, fluxes, peaks, profiles, read, records,
                                    reference_window, save, stamp, trajectory)
from check_precision_storage import samples, storage_stats
from cloud_isotopes import inventory, differences, inflow_rate, compare_inventory
from cloud_prefix import pinned_provenance


def rounding(data):
    for name in ("matched", "factored", "restored"):
        files = [records(data/"wide"/f"{name}-{p}.csv") for p in (128,192,256)]
        for a,b,c in zip(*files, strict=True):
            assert all(a[key] == b[key] == c[key] for key in ("step","k","rho","T","mass"))
            for field in ("native_gap","shifted_gap"):
                low,mid,high = [float(row[field]) for row in (a,b,c)]
                assert mid == high
                if low != high:
                    yield dict(path=name, step=a["step"], shell=a["k"], field=field,
                               bits128=low, bits192=mid, bits256=high, ulps=(low-high)/ulp(high))


def audit(data, out):
    start, stop = 1494, 1502
    root = data/"window"
    pin = root/"pin"
    pinned_provenance(root, pin/"prefix.sha256", range(start, stop+1))
    previous = next(iter(records(pin/"diagnostics.csv")))
    ref = reference_window(pin, start, stop, slice_clock=stamp(previous, "time"))
    goals = [stamp(r, "time") for r in ref]
    cfg, t, initial = read(checkpoint(root, start), precise=True)
    before = inventory(initial)
    bc = tomllib.loads((root/"boundary.toml").read_text())
    assert bc["inner_kind"] == "wall" and bc["outer_kind"] == "inflow" and "Y_outer" not in bc
    rate = inflow_rate(root, initial)
    assert rate > 0 and t == stamp(previous, "time")
    out.mkdir()
    balances, budgets, drift, work, fields = [], [], [], [], []
    flux = {}
    for name in ("managed", "matched", "factored", "restored"):
        managed = name == "managed"
        folder = root if managed else data/name
        if managed:
            steps = ref
        else:
            steps, _ = trajectory(root, folder, start, previous, ref, targets=goals)
            flux[name] = fluxes(initial, folder, steps)
        assert [stamp(r, "time") for r in steps] == goals
        work.append(cost(name, None if managed else folder, steps))
        probes = data/("storage" if managed else "wide")
        precisions = (128,192) if managed else (192,256)
        gas = list(samples(root, folder, probes, steps, start=start, name=name, managed=managed,
                           precisions=precisions))
        for row in gas:
            if managed:
                row.update(native_gap=row["correction"], shifted_gap=None)
            balances.append(row)
        budgets.append(dict(path=name, **storage_stats(gas)))
        accreted = Fraction(0)
        sensitivities = []
        for r, probe in zip(steps, gas, strict=True):
            k = int(r["step"])
            file = checkpoint(root,k) if managed else folder/f"trial-{k}.h5"
            c, epoch, state = read(file, precise=True)
            assert c == cfg and state["r"] == initial["r"] and epoch == stamp(r,"time")
            accreted += Fraction(rate)*Fraction(float(r["dt_s"]))
            sensitivities.append(probe["isotope"])
            drift.append(dict(path=name, step=k, max_K=max(state["T"]), isotope_erg=fsum(sensitivities),
                              **differences(before, inventory(state), accreted)))
            if name in ("factored", "restored"):
                for row in profiles(data/"matched"/file.name, file):
                    if row["field"] in ("T", "rho", "x_chem_2", "u", "E_1", "F_1"):
                        fields.append(dict(path=name, step=k, **row))
    # Independent public reader uses no H₂ data and recovers elapsed
    # time directly from checkpoint clocks, without the step ledger.
    public = list(compare_inventory(root, start, list(range(start+1,stop+1))))
    for row, replay in zip(public, drift[:len(ref)], strict=True):
        for key in ("step","max_K","initial_g","defect_g","carried_g","abundance_g",
                    "proton_scale_erg","changed_entries","inflow_g"):
            assert row[key] == replay[key], key
    save(out/"managed.csv", public)
    save(out/"rounding.csv", rounding(data))
    save(out/"work.csv", work)
    save(out/"inventory.csv", drift)
    save(out/"energy.csv", balances)
    save(out/"totals.csv", budgets)
    save(out/"profiles.csv", fields)
    save(out/"flux.csv", peaks(cfg, initial, flux, ("matched","factored","restored","matched"), interior=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    audit(*map(Path, sys.argv[1:]))
