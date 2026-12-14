"""Audit equal-clock gravity comparisons from midpoint_energy_window.jl and cloud_retry_window.jl."""
import math
from pathlib import Path
import sys

from check_radiation_trace import rows, save
from cloud_prefix import clock, clock_after
from cloud_ledger_balance import consistent
from compare_cloud_states import read, compare


def checked(label, initial, target, budgets, checkpoint, bins):
    """Require a contiguous physical history and the same mesh at every acceptance."""
    cfg, start, base = read(initial, precise=True)
    end = read(target, precise=True)[1]
    previous = start
    first = clock(initial)[0]
    assert len(budgets) >= bins
    for k, r in enumerate(budgets, first+1):
        state = checkpoint(k)
        current, t, dt, lo = clock(state, precise=True)
        c, now, fields = read(state, precise=True)
        assert current == int(r["step"]) == k and dt == float(r["dt_s"])
        assert c == cfg and fields["r"] == base["r"] and previous < now <= end
        assert now == clock_after(previous, dt) == (t, lo) == (float(r["time_s"]), float(r["time_lo_s"]))
        assert (fields["T"][0], fields["rho"][0], fields["x_chem_2"][0]) == tuple(
            float(r[name]) for name in ("centre_K", "centre_rho", "centre_xH2"))
        assert float(r["dE_tot"])+float(r["flux_work"])-float(r["src_net"]) == float(r["imbalance"])
        assert float(r["absolute_erg"]) >= abs(float(r["signed_erg"]))
        previous = now
    assert previous == end
    def total(name, *, absolute=False):
        return math.fsum(abs(float(r[name])) if absolute else float(r[name]) for r in budgets)
    summary = dict(solver=label, bins=bins, steps=len(budgets), elapsed_s=total("dt_s"),
                   signed_erg=total("imbalance"), gross_erg=total("imbalance",absolute=True),
                   outward_erg=total("flux_work"), rad_abs_erg=total("absolute_erg"),
                   rad_signed_erg=total("signed_erg"), escaped_erg=total("escaped_erg"),
                   held_erg=total("held_erg"), centre_K=fields["T"][0], centre_rho=fields["rho"][0],
                   centre_xH2=fields["x_chem_2"][0])
    assert all(math.isfinite(v) for k,v in summary.items() if k!="solver")
    return summary, state


def check_terms(folder, original):
    """Sum actual stage rows a second way, retaining combined thermal equations."""
    stages = iter(rows(folder/"stages.csv"))
    results = []
    for budget,term,binding in zip(original, rows(folder/"terms.csv"), rows(folder/"binding.csv"), strict=True):
        key = budget["bins"],budget["step"]
        assert all((r["bins"],r["step"])==key for r in (term,binding))
        assert term["imbalance"]==budget["imbalance"]
        thermal, momentum = [], []
        for stage in ("tr","bdf"):
            block = [next(stages) for k in range(100)]
            for k,entry in enumerate(block,1):
                assert (entry["bins"],entry["step"])==key and int(entry["k"])==k and entry["stage"]==stage
                gas,rad = float(entry["energy"]),float(entry["radiation"])
                assert entry["combined"] in ("true","false")
                total = gas if entry["combined"]=="true" else gas+rad
                assert total==float(entry["total"]) and total/float(entry["acoustic"])==float(entry["fraction"])
                thermal.append(total)
                momentum.append(float(entry["momentum_inner"]))
            peak = max(block,key=lambda r:abs(float(r["fraction"])))
            results.append(dict(bins=key[0],step=key[1],stage=stage,
                combined=sum(r["combined"]=="true" for r in block),
                thermal_erg=math.fsum(thermal[-100:]),momentum_erg=math.fsum(momentum[-100:]),
                max_fraction_shell=peak["k"],signed_fraction=peak["fraction"]))
        # A sum over 2 x 100 shell rows can differ by accumulated roundoff
        # from the ledger that separates gas and six groups before adding.
        scale = float(term["gas_abs"])+float(budget["absolute_erg"])
        consistent(math.fsum(thermal),float(term["gas"])+float(term["radiation"]),scale,7*len(thermal))
        consistent(math.fsum(momentum),float(term["momentum"]),math.fsum(map(abs,momentum)),len(momentum))
        pieces = [float(term[k]) for k in ("gravity","gas_store","rad_store","line","remainder")]
        consistent(math.fsum(thermal+momentum+pieces),float(term["imbalance"]),
                   scale+math.fsum(map(abs,momentum+pieces)),8*len(thermal)+len(pieces))
    assert next(stages,None) is None
    return results


def envelope(folder):
    """Compare the outermost tenth of this 100-shell mesh with the full thermal sum."""
    result = []
    stages, shells, terms = (rows(folder/(n+".csv")) for n in ("stages","shells","terms"))
    for n in (1,2,4):
        def select(records):
            return [r for r in records if int(r["bins"])==n]
        block, endpoints, pieces = map(select,(stages,shells,terms))
        expected = [(int(row["step"]),k) for row in pieces for k in range(1,101)]
        assert [(int(r["step"]),int(r["k"])) for r in endpoints]==expected
        outer = [r for r in endpoints if int(r["k"])>90]
        same = sum(float(r["lower_delta"])==0==float(r["upper_delta"]) for r in outer)
        total = math.fsum(float(r["total"]) for r in block)
        far = math.fsum(float(r["total"]) for r in block if int(r["k"])>90)
        result.append(dict(bins=n,thermal_erg=total,outer_ten_erg=far,
            peak_abs_fraction=max(abs(float(r["fraction"])) for r in block),
            outer_samples=len(outer),outer_unchanged_products=same,
            storage_gap_erg=math.fsum(float(r["gas_store"]) for r in pieces),
            remaining_gravity_erg=math.fsum(float(r["gravity"]) for r in pieces),
            mass_reference_erg=math.fsum(float(r["reference_erg_g"])*float(r["mass_gap_g"]) for r in pieces)))
    return result


def audit(root, trial, out, split=False):
    raw, native = trial/"raw", trial/"native"
    out.mkdir()
    start = root/"ck/ck_000000259.h5"
    end = root/"ck/ck_000000263.h5"
    original = rows(raw/"budgets.csv")
    save(out/"stages.csv",check_terms(trial/"terms",original))
    base = [r for r in original if r["bins"]=="1"]
    modified = []
    for step,rad in zip(rows(native/"sequence.csv"), rows(native/"radiation.csv"), strict=True):
        assert step["step"]==rad["step"] and step["dt_s"]==rad["dt_s"]
        modified.append({**step,**rad})
    a,left = checked("parent",start,end,base,lambda k: raw/f"b1-{k}-end.h5",0)
    b,right = checked("corrected",start,end,modified,lambda k: native/f"trial-{k}.h5",0)
    assert a["elapsed_s"]==b["elapsed_s"]
    save(out/"window.csv",[a,b])
    save(out/"endpoints.csv",list(compare(left,right)))
    if not split:
        return
    save(out/"corrected-stages.csv",check_terms(trial/"corrected",rows(trial/"split/budgets.csv")))
    save(out/"envelope.csv",envelope(trial/"corrected"))
    start,end = raw/"b1-264-end.h5",raw/"b1-265-end.h5"
    resolutions, profiles = [], []
    points = {}
    for label, path in (("parent",raw),("corrected",trial/"split")):
        for bins in (1,2,4):
            data = [r for r in rows(path/"budgets.csv") if int(r["bins"])==bins and int(r["step"])>=265]
            if label=="parent" and bins==1:
                data = [r for r in data if int(r["step"])==265]
            summary,point = checked(label,start,end,data,lambda k: path/f"b{bins}-{k}-end.h5",bins)
            resolutions.append(summary)
            points[label,bins] = point
    for key, target in points.items():
        label,bins = key
        if bins<4:
            profiles.extend(dict(solver=label,bins=bins,**r) for r in compare(points[label,4],target))
        if label=="corrected":
            profiles.extend(dict(solver="difference",bins=bins,**r) for r in compare(points["parent",bins],target))
    save(out/"resolution.csv",resolutions)
    save(out/"profiles.csv",profiles)


if __name__=="__main__":
    assert len(sys.argv)==4 or (len(sys.argv)==5 and sys.argv[4]=="--split")
    audit(*map(Path,sys.argv[1:4]),split=len(sys.argv)==5)
