"""Check the recovered H2 sources and partition against independent refinement records."""
import csv
from math import fsum, remainder
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ledger_balance import rows, consistent


def check_terms(t, cells, *, nz=100):
    if [(c["step"], c["bins"], c["seq"], c["k"]) for c in cells] != [
            (t["step"], t["bins"], t["seq"], k) for k in range(1,nz+1)]:
        raise ValueError("Unmatched shells")
    gas = [c[k] for c in cells for k in ("tr_gas","bdf_gas")]
    gross = fsum(map(abs,gas))
    consistent(fsum(gas), t["gas"], gross, len(gas))
    consistent(gross, t["gas_abs"], gross, len(gas))
    for stage in ("tr","bdf"):
        sources = [c[stage+"_line"] for c in cells]
        scale = fsum(map(abs,sources)) + gross
        consistent(fsum(sources), t[stage+"_line"], scale, len(cells))
        # The held loss is applied to each gas row as a power, then
        # reconstructed here after integration and differencing.
        consistent(fsum(sources), t[stage+"_held"], scale, len(cells))
    held = [t["tr_held"], t["bdf_held"]]
    consistent(fsum(held), t["held_erg"], fsum(map(abs, held)), 4)
    if t["escaped_erg"]-t["held_erg"] != t["line"]:
        raise ValueError("Wrong signed H2 closure")
    change = [c["change"] for c in cells]
    storage = [c["storage"] for c in cells]
    consistent(fsum(change), t["dgas"], fsum(map(abs,change)), len(cells))
    consistent(fsum(change)-fsum(storage), t["gas_store"],
               fsum(map(abs,change+storage)), 2*len(cells))
    mass = [c["mass_gap_g"] for c in cells]
    consistent(fsum(mass), t["mass_gap_g"], fsum(map(abs,mass)), len(cells))
    terms = [t[k] for k in ("radiation","rad_store","gas","gas_store","momentum",
                            "gravity","line","remainder")]
    consistent(fsum(terms),t["imbalance"],fsum(map(abs,terms)),len(terms))


def outer_response(shells):
    """Report the outer tenth by shell count. Never filter on residual size."""
    outer = [x for x in shells if x["k"]>90]
    samples = [(x[p+"_gas"],x[p+"_spacing"]) for x in outer for p in ("tr","bdf")]
    if not samples or any(q<=0 for _,q in samples):
        raise ValueError("Invalid resolution probe")
    if any(x["same_T"] not in (0,1) or x["same_rho"] not in (0,1) or
           x["store_gap"]!=x["change"]-x["storage"] for x in outer):
        raise ValueError("Invalid storage record")
    # Fixed rates and history, uniform local product spacing. This
    # idealized lattice permits any integer shift at either stage.
    return dict(outer_count=len(outer),outer_gas=fsum(r for r,_ in samples),
                outer_abs=fsum(abs(r) for r,_ in samples),
                outer_nearest_abs=fsum(abs(remainder(r,q)) for r,q in samples),
                outer_over_half=sum(abs(r)>q/2 for r,q in samples),
                outer_store=fsum(x["store_gap"] for x in outer),
                outer_product=fsum(x["product_gap"] for x in outer),
                outer_flat=sum(x["lower_delta"]==x["upper_delta"]==0 for x in outer),
                outer_fixed_T=sum(x["same_T"]==1 for x in outer),
                outer_fixed_rho=sum(x["same_rho"]==1 for x in outer))


def summarize(folder, archive):
    terms = list(rows(folder/"terms.csv"))
    cells = list(rows(folder/"shells.csv"))
    if len(cells) != len(terms)*100:
        raise ValueError("Incomplete reconstruction")
    for i,t in enumerate(terms):
        check_terms(t,cells[i*100:(i+1)*100])
    controls = list(rows(archive/"gravity.csv"))
    if len(controls)!=len(terms) or any(t["step"] not in (229,240)
            or t["bins"] not in (1,2,4,8) for t in terms):
        raise ValueError("Changed step count")
    for step in (229,240):
        for bins in (1,2,4,8):
            def group(data):
                return [x for x in data if (x["step"],x["bins"])==(step,bins)]
            sub = group(terms)
            if not sub or [r["seq"] for r in sub]!=list(range(1,len(sub)+1)):
                raise ValueError("Invalid substep sequence")
            for t,c in zip(sub,group(controls),strict=True):
                for key in ("dt_used","imbalance","flux_work","gravity","temporal"):
                    if t[key]!=c[key]:
                        raise ValueError(f"Changed {key} at {step}/{bins}")
            def total(key):
                return fsum(x[key] for x in sub)
            shells = group(cells)
            by_zone = [fsum(y[k] for y in shells if y["k"]==j for k in ("tr_gas","bdf_gas"))
                       for j in range(1,101)]
            peak = max(range(100),key=lambda j: abs(by_zone[j]))
            reference, = {t["reference_erg_g"] for t in sub}
            yield dict(step=step,bins=bins,
                       **{k:total(k) for k in ("imbalance","radiation","rad_store","gas","gas_store",
                                              "momentum","gravity","line","remainder","temporal",
                                              "gas_abs","flux_work")},
                       peak_shell=peak+1,peak_gas=by_zone[peak],**outer_response(shells),
                       mass_gap_g=total("mass_gap_g"),reference_work=reference*total("mass_gap_g"))


if __name__=="__main__":
    result = list(summarize(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
