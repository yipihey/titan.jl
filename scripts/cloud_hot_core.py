"""Check radiation energy scales and temperatures outside the LW shielding fit.

python3 -B scripts/cloud_hot_core.py SLICE > hot.csv
All radiation ledger values refer to accepted stages. Molecular inventories
and temperatures are instantaneous endpoint measurements.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_chemistry import M_H
from cloud_prefix import clock_after, history, recorded_span, pinned_provenance
from compare_cloud_states import read, shell_volume


def inventory(s):
    """Use the chemical network's nH_tot and local H₂ fractions."""
    outside = []
    amounts = []
    for i,(t,rho,p,d,x) in enumerate(zip(s["T"],s["rho"],s["Y_nuc_1"],s["Y_nuc_2"],
                                        s["x_chem_2"],strict=True)):
        if not (0<t<math.inf and 0<rho<math.inf and p>=0 and d>=0 and 0<=x<=1):
            raise ValueError("Invalid H₂ inventory")
        count = shell_volume(*s["r"][i:i+2])*rho*(p+2*d)*x/(2*M_H)
        amounts.append(count)
        # The documented endpoints of h2_lw_shield are inclusive.
        if not 10<=t<=1e4:
            outside.append(i)
    total = math.fsum(amounts)
    fraction = math.fsum(amounts[i] for i in outside)/total if total else None
    return dict(outside=len(outside),outside_H2_share=fraction,
                max_xH2_outside=max((s["x_chem_2"][i] for i in outside),default=None))


def report(root):
    pin=root/"pin"
    start,stop=recorded_span(pin,1)
    pinned_provenance(root,pin/"prefix.sha256",range(start,stop+1))
    def ledger(name):
        return history(pin/(name+".csv"),((n,None) for n in range(start+1,stop+1)))[1]
    previous,stamp,initial=read(root/f"ck/ck_{start:09d}.h5",precise=True)
    for cost,energy,rad in zip(ledger("solver"),ledger("conservation"),ledger("radiation_budget"),strict=True):
        step=int(cost["step"])
        dt=float(cost["dt_s"])
        cfg,clock,state=read(root/f"ck/ck_{step:09d}.h5",precise=True)
        if (dt<=0 or cost["mode"]!="trbdf2" or clock_after(stamp,dt)!=clock or
                clock!=(float(cost["time_s"]),float(cost["time_lo_s"])) or dt!=float(rad["dt_s"]) or
                previous!=cfg or state["r"]!=initial["r"]):
            raise ValueError("Unexpected duration, clock or configuration")
        stamp=clock
        balance=float(energy["dE_tot"])+float(energy["flux_work"])-float(energy["src_net"])
        signed,gross,peak,stored=map(float,(rad["signed_erg"],rad["absolute_erg"],
                                            rad["gross_erg"],rad["energy_erg"]))
        shell=int(rad["shell"])
        group=int(rad["group"])
        if not (0<shell<=len(state["rho"]) and f"E_{group}" in state and
                balance==float(energy["imbalance"]) and math.isfinite(balance) and
                0<stored<math.inf and 0<=peak<=gross<math.inf and abs(signed)<=gross and
                peak/stored==float(rad["relative"])):
            raise ValueError("Inconsistent energy budget")
        escaped=float(energy["h2_escaped_erg"])
        yield dict(step=step,T=state["T"][0],rho=state["rho"][0],xH2=state["x_chem_2"][0],
                   **inventory(state),peak_shell=shell,group=group,local_ratio=peak/stored,
                   absolute_erg=gross,signed_erg=signed,imbalance_erg=balance,
                   escaped_erg=escaped,absolute_over_escape=gross/escaped if escaped>0 else None)


if __name__=="__main__":
    rows=list(report(Path(sys.argv[1])))
    out=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
