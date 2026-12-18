"""Verify inventories, energy and thermal support after local ion relaxation."""
from itertools import product
from math import fsum, isfinite, log10, ulp
from pathlib import Path
import sys

from check_precision_chemistry import MODELS, N, STEPS, support
from check_lw_shielding import planck
from cloud_ledger_balance import rows
from cloud_prefix import pinned_provenance
from compare_cloud_forces import snapshot
from compare_projection_window import records, save
from refinement_cost import stamp

K = 1.380649e-16
PARTS = (1,2,4)
GASES = MODELS[1:]


def results(path):
    data = {}
    for r in records(path):
        key = int(r["step"]),r["model"],int(r.get("parts",1)),int(r["k"])
        assert key not in data
        data[key] = {k:float(v) for k,v in r.items() if k!="model"}
        assert all(map(isfinite,data[key].values()))
    return data


def verify(a,r,s,i,exchange):
    n = a["nH_tot"]
    observed = {"H":fsum((r["nH"],r["nHp"],2*r["nH2"],r["nHm"],2*r["nH2p"],r["nHD"])),
        "D":fsum((r["nD"],r["nDp"],r["nHD"])),
        "He":fsum((r["nHe"],r["nHep"],r["nHepp"])),
        "charge":r["ne"]+r["nHm"]}
    targets = {"H":n,"D":n*a["d_over_h"],"He":fsum((a["nHe"],a["nHep"],a["nHepp"])),
        "charge":fsum((r["nHp"],r["nHep"],2*r["nHepp"],r["nDp"],r["nH2p"]))}
    inventory = max(abs(observed[k]-t)/t for k,t in targets.items())
    assert min(value for key,value in r.items() if key.startswith(("n","E")))>0
    # One sum and subsequent division can round differently than Julia.
    assert r["err"]<=64*ulp(1.) and inventory<=68*ulp(1.)
    rad = fsum(v for g in range(1,7) for v in (r[f"E{g}"],-s[f"E_{g}"][i])) if exchange else 0.
    scale = n*K*a["T"]
    error = abs(fsum(((r["u"]-a["energy"])*a["rho"],rad)))/scale
    # Each substep checks the thermal defect using its starting T. Allow
    # two times the requested scale per step for the independent end-to-end
    # sum here. These bounds apply to this sample of positive hot states.
    assert error<=r["parts"]*128*ulp(1.) and r["rate_err"]<=64*ulp(1.)
    assert min(r["ratio"],r["formation"],r["destruction"])>0
    # Independently integrate the Planck denominator and reconstruct the
    # forward coefficient, including the existing upper temperature limit.
    # Allow for the summed exponential tail and rounded powers of ten.
    E2 = r["E2"] if exchange else s["E_2"][i]
    assert abs(E2/planck(r["T"],(0.7551,11.2))/r["ratio"]-1)<128*ulp(1.)
    assert r["T"]>1.
    l = log10(min(32000.,r["T"]))
    k = 10**(-19.38-1.523*l+1.118*l*l-0.1269*l*l*l)
    assert abs(k*r["nH"]*r["nHp"]/r["formation"]-1)<128*ulp(1.)
    return inventory,error,rad/scale


def report(root,ref,source,out):
    pinned_provenance(root,root/"pin/prefix.sha256",STEPS)
    diagnostics = list(rows(root/"pin/diagnostics.csv"))
    anchor = 1308,stamp(diagnostics[0],"time")
    times = {int(r["step"]):r["dt_s"] for r in diagnostics}
    base = list(rows(ref/"species.csv"))
    eq = results(ref/"cases.csv")
    summary = []
    forces = []
    for mode in ("finite","exchange"):
        data = results(source/(mode+".csv"))
        assert set(data)==set(product(STEPS,GASES,PARTS,range(1,N+2)))
        for step in STEPS:
            snap = snapshot(root,step,anchor=anchor)
            raw = [r for r in base if r["step"]==step]
            assert len(raw)==len(snap.mass) and all(
                (r["k"],r["rho"],r["T"])==(i+1,snap.state["rho"][i],snap.state["T"][i])
                for i,r in enumerate(raw))
            for name,parts in product(GASES,PARTS):
                block = [data[step,name,parts,k] for k in range(1,N+2)]
                for i,r in enumerate(block):
                    assert times[step]==r["dt"]
                    k = i+1
                    a = raw[i]
                    inventory,error,rad = verify(a,r,snap.state,i,mode=="exchange")
                    fine = data[step,name,4,k]
                    thermal = eq[step,name,1,k]
                    summary.append(dict(mode=mode,step=step,k=k,model=name,parts=parts,
                        inventory=inventory,energy=error,radiation=rad,
                        dT_fine=r["T"]/fine["T"]-1,dp_fine=r["p"]/fine["p"]-1,
                        dT_eq=r["T"]/thermal["T"]-1,dp_eq=r["p"]/thermal["p"]-1,
                        above_fit=int(r["T"]>32000),
                        net_association=r["formation"]-r["destruction"],
                        z1_ratio=r["nH2p"]/(r["nHp"]+r["nHep"])))
                row = support(step,snap,raw,name,[r["p"] for r in block],block[0]["T"],
                              2*block[0]["nH2p"]/raw[0]["nH_tot"])
                forces.append(dict(mode=mode,parts=parts,**row))
    save(out/"checks.csv",summary)
    save(out/"support.csv",forces)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected MASS EQUILIBRIUM EXPERIMENT OUTPUT with assertions enabled")
    report(*map(Path,sys.argv[1:]))
