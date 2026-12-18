"""Verify the energetic origin of matched Run 98 thermal closure differences."""
import argparse
from fractions import Fraction
from math import fsum, pi, ulp
from pathlib import Path
import tomllib

from check_refined_balance import check_terms
from check_envelope_energy import in_both_references, isotope_changes
from cloud_ledger_balance import consistent, rows
from cloud_prefix import clock_after
from cloud_binding import CHI_H, M_H
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import read, shell_volume, checkpoint_config
from compare_projection_window import save
from cloud_spectrum import check

B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
MEASURES = ("imbalance","gas","radiation","gas_store","rad_store","gravity",
            "momentum","line","remainder","mass_gap_g","escaped_erg")


def group_budget(cloud,rad,a,b):
    check([(r["k"],r["g"]) for r in cloud]==[(k,g) for k in range(1,102) for g in range(1,7)],
          "Missing group or shell")
    values = [r[key] for r in cloud for key in ("tr","bdf")]
    gross = fsum(map(abs,values))
    consistent(fsum(values),rad["signed_erg"],gross,len(values))
    consistent(gross,rad["absolute_erg"],gross,len(values))
    for i,row in enumerate(cloud):
        k = i//6
        V = shell_volume(*a["r"][k:k+2])
        delta = (b["E"][i]-a["E"][i]) + (b["radiation_lo"][i]-a["radiation_lo"][i])
        check(V*delta==row["change"],"Lost group energy or remainder")
    return gross


def density_change(a,b):
    """Integrate both density words exactly over the binary64 shell volumes."""
    def densities(s):
        tail = s.get("rho_lo",[0.]*len(s["rho"]))
        return [Fraction(x)+Fraction(y) for x,y in zip(s["rho"],tail,strict=True)]
    return sum((y-x)*Fraction(shell_volume(*a["r"][k:k+2]))
               for k,(x,y) in enumerate(zip(densities(a),densities(b),strict=True)))


def audit(data,tag,tables,*,trial=None):
    base = trial if trial is not None else data/("late" if tag=="original" else tag)
    stages = trial if trial is not None else data/("polish-stage" if tag=="polish" else tag)
    shifted = tag in ("fixed","both")
    folder = data/(tag+"-budget") if trial is None else trial.parent/"budget"
    terms,shells,scales,groups = (list(rows(folder/(key+".csv"))) for key in
                                   ("terms","shells","scales","groups"))
    check(len(terms)==7 and len(shells)==len(scales)==707 and len(groups)==4242,
          "Incomplete stage reconstruction")
    start = data/"late" if trial is None else trial.parent
    config,epoch,initial = read(start/"initial.h5",precise=True)
    cfg = checkpoint_config(config)
    tol = cfg["solver"]["newton_tol"]
    bc = tomllib.loads((data/"cloud"/"boundary.toml").read_text())
    check(bc["inner_kind"]=="wall" and bc["outer_kind"]=="inflow" and
          initial["u"][-1]==bc["u_outer"]<0 and initial["r"][0]==0,"Wrong boundary")
    inflow = -(4*pi*initial["r"][-1]**2)*bc["u_outer"]*bc["rho_outer"]
    reference = -CHI_H*cfg["microphysics"]["x_primordial"]/M_H
    j = 0
    for n in (1,2,4):
        ref,stage = base/str(n),stages/str(n)
        seq,rad,energy,thermal = (list(rows(path)) for path in
            (ref/"sequence.csv",ref/"radiation.csv",stage/"stage-energy.csv",stage/"thermal.csv"))
        check(len(thermal)==101*n and len(seq)==len(rad)==len(energy)==n,"Missing substep")
        a,old = initial,epoch
        dt = fsum(r["dt_s"] for r in seq)
        check(dt==368.59643787184564,"Wrong physical time")
        selected = terms[j:j+n]
        zones = []
        for i,(s,r,e) in enumerate(zip(seq,rad,energy,strict=True),1):
            t = terms[j]
            key = (707,n,i)
            def match(x):
                return (x["step"],x["bins"],x["seq"])==key
            check(match(t) and match(e) and e["bin"]==i and e["dt_used"]==s["dt_s"]==t["dt_used"]
                  and s["step"]==r["step"]==706+i and
                  all(s[k]==e[k]==t[k] for k in ("imbalance","flux_work","held_erg","escaped_erg"))
                  and s["dE_tot"]==e["dE_tot"] and s["src_net"]==e["src_net"]
                  and s["dE_tot"]+s["flux_work"]-s["src_net"]==s["imbalance"],"Changed energy ledger")
            cfg,clock,b = read(ref/f"trial-{706+i}.h5",precise=True)
            check(config==cfg and b["r"]==initial["r"] and clock==clock_after(old,s["dt_s"])==
                  clock_after(epoch,dt*(i/n))==(s["time_s"],s["time_lo_s"]),"Changed clock or grid")
            cells = shells[101*j:101*(j+1)]
            points = scales[101*j:101*(j+1)]
            cloud = groups[606*j:606*(j+1)]
            check_terms(t,cells,nz=101)
            check(t["reference_erg_g"]==reference and b["u"][-1]==bc["u_outer"],"Wrong reference")
            # Sum exact differences of the binary64 density samples before
            # the boundary term. Allow for the spherical area, two mass
            # products and the two TR-BDF2 weights in the solver.
            stored = density_change(a,b)
            incoming = Fraction(s["dt_s"])*Fraction(inflow)
            consistent(float(stored-incoming),t["mass_gap_g"],float(abs(stored)+incoming),10)
            check(all(map(match,cloud)),"Changed group schedule")
            gross = group_budget(cloud,r,a,b)
            consistent(t["radiation"],r["signed_erg"],gross,2*len(cloud))
            for k,(cell,power,scale) in enumerate(zip(cells,thermal[(i-1)*101:i*101],points,strict=True)):
                check(match(power) and match(scale) and scale["k"]==power["k"]==cell["k"]==k+1
                      and b["T"][k]==cell["T_K"],"Changed shell")
                zone = dict(mode=tag,bins=n,seq=i,k=k+1,r_cm=cell["r_cm"],T_K=cell["T_K"],
                            mass_gap_g=cell["mass_gap_g"],same_T=cell["same_T"],same_rho=cell["same_rho"],
                            mass_spacing_g=ulp(b["rho"][k])*shell_volume(*b["r"][k:k+2]),
                            reference_shift=reference*cell["mass_gap_g"])
                for q,h,weight in (("tr",GAMMA,1+B),("bdf",C2,1.)):
                    combined = scale[q+"_combined"]
                    limit = scale[q+"_limit"]
                    cs = scale[q+"_cs"]
                    check(combined in (0,1) and limit==tol*weight*scale[q+"_mass"]*(cs*cs)
                          and limit>0,"Bad gas scale")
                    radiation = [x[q] for x in cloud[6*k:6*(k+1)]]
                    # Compare independently summed original rows to the
                    # split gas equation, allowing one spacing per term.
                    raw = (weight*(s["dt_s"]*h))*power[q]
                    gas = cell[q+"_gas"]
                    total = fsum([gas,*radiation])
                    magnitude = abs(raw)+abs(gas)+fsum(map(abs,radiation))
                    consistent(total,raw if combined else fsum([raw,*radiation]),magnitude,8)
                    zone[q+"_gas"] = gas
                    zone[q+"_rad"] = fsum(radiation)
                    zone[q+"_combined"] = combined
                    zone[q+"_normalized"] = gas/limit
                    zone[q+"_total"] = total
                zone["net"] = fsum((zone["tr_total"],zone["bdf_total"]))
                zone["original_net"],zone["shifted_net"] = in_both_references(
                    zone["net"],cell["mass_gap_g"],reference,shifted)
                zone["isotope_change"] = isotope_changes(initial,b,k)
                zone["isotopes_changed"] = sum(initial[f"Y_nuc_{i}"][k]!=b[f"Y_nuc_{i}"][k]
                                               for i in range(1,20))
                zones.append(zone)
            j += 1
            a,old = b,clock
        tables.extend(zones)
        by_shell = [fsum(z["net"] for z in zones if z["k"]==k) for k in range(1,102)]
        peak = max(range(101),key=lambda k:abs(by_shell[k]))
        def add(key):
            return fsum(t[key] for t in selected)
        base_values,shifted_values = zip(*(in_both_references(
            t["imbalance"],t["mass_gap_g"],reference,shifted) for t in selected))
        # Sort by magnitude of the signed sum in each shell. The
        # cumulative 90% measure is descriptive and never a solver gate.
        shell_order = sorted(range(101),key=lambda k:abs(by_shell[k]),reverse=True)
        thermal_abs = fsum(map(abs,by_shell))
        count = next(k for k in range(1,102)
                     if fsum(abs(by_shell[i]) for i in shell_order[:k])>=0.9*thermal_abs)
        yield dict(mode=tag,parts=n,**{k:add(k) for k in MEASURES},
                   gross=fsum(abs(t["imbalance"]) for t in selected),
                   inflow_g=dt*inflow,mass_reference=add("mass_gap_g")*reference,
                   original_imbalance=fsum(base_values),original_gross=fsum(map(abs,base_values)),
                   shifted_imbalance=fsum(shifted_values),shifted_gross=fsum(map(abs,shifted_values)),
                   outer_changed=sum(z["isotopes_changed"] for z in zones if z["k"]==101),
                   max_isotope_change=max(abs(z["isotope_change"]) for z in zones),
                   sum_abs_by_shell=thermal_abs,shells_90pct=count,
                   outer_ten_net=fsum(by_shell[-10:]),outer_ten_abs=fsum(map(abs,by_shell[-10:])),
                   peak_shell=peak+1,peak_net=by_shell[peak],net_thermal=fsum(by_shell),
                   max_gas_ratio=max(abs(z[q+"_normalized"]) for z in zones for q in ("tr","bdf")))


def report(data,out,*,arithmetic=False):
    out.mkdir()
    zones = []
    tags = ("original","polish","factored","both") if arithmetic else ("original","polish")
    save(out/"summary.csv",(r for tag in tags for r in audit(data,tag,zones)))
    save(out/"zones.csv",zones)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--arithmetic",action="store_true")
    report(**vars(parser.parse_args()))
