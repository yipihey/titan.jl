"""Reduce paired offline Run 58 trials. Usage: ... TRIAL_DIR > gains.csv"""
import csv
import math
from pathlib import Path
import sys

REFERENCE = Path(__file__).resolve().parents[1] / "docs/verification/z19-density/nested199/pulse/enthalpy"


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def numeric(path,columns=None):
    for row in rows(path):
        values = {key:float(row[key]) for key in columns or row}
        if not all(map(math.isfinite,values.values())):
            raise ValueError(f"Nonfinite trial data in {path}")
        yield values


def key(row):
    return row["step"],row["n"],row["h"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reduce_pair(lo,centre,hi):
    h = hi["h"]
    def diff(k):
        return hi[k]-lo[k]

    # Common-face transfer and half the difference in net shell heating
    # both have units of energy, so normalize by the measured seed.
    q = (diff("dUo")-diff("dUi"))/2
    require(q>0 and diff("dUi")<0<diff("dUo"),"Reversed perturbation")
    def jump(suffix):
        return diff("To"+suffix)-diff("Ti"+suffix)
    def logjump(suffix):
        def lr(k):
            return math.log1p(diff(k)/lo[k])
        return lr("To"+suffix)-lr("Ti"+suffix)

    def one_sided(r):
        return (r["face"]-centre["face"])*2/(r["dUo"]-r["dUi"])
    # Express the convective energy difference in kelvin using the
    # measured starting capacities. This is a scale comparison only.
    ci,co = diff("dUi")/diff("Ti0"),diff("dUo")/diff("To0")
    require(min(ci,co)>0,"Unexpected thermal response")
    net_K = diff("outer")/co - diff("inner")/ci
    return dict(seed_erg=q/2,seed_net_fraction=(diff("dUo")+diff("dUi"))/q,
                log_step_ratio=logjump("0")/(2*h),seed_K=jump("0")/2,gain_K=jump("")/jump("0"),
                gain_log=logjump("")/logjump("0"),common=diff("face")/q,
                net_pair=(diff("outer")-diff("inner"))/(2*q),
                net_at_initial_capacity=net_K/jump("0"),
                side_spread=abs(one_sided(hi)-one_sided(lo)),
                dw_dh=diff("w")/(2*h),du_dh=diff("u")/(2*h))


def reduce_trials(path):
    columns = ("step","time_s","time_lo_s","inner_K","outer_K")
    reference = {r["step"]:r for r in numeric(REFERENCE/"response.csv",columns)}
    frozen = {(int(r["step"]),float(r["h"])):float(r["rate"])
              for r in rows(REFERENCE/"drivers/feedback.csv") if r["mode"]=="full"}
    stages = list(numeric(REFERENCE/"exchange.csv"))
    energy = list(numeric(REFERENCE/"step69/stage-energy.csv"))
    runs = list(numeric(path/"trials.csv"))
    substeps = list(numeric(path/"steps.csv"))
    sizes = (2**-12,2**-13)
    cases = {(step,n,h) for step in (64,69) for n in (1,2)
             for h in (0.,sizes[0],-sizes[0],sizes[1],-sizes[1])}
    states = {key(row):row for row in runs}
    require(len(states)==len(runs) and set(states)==cases,"Unexpected or missing trials")
    require(len(substeps)==sum(n for _,n,_ in cases),"Unexpected substeps")
    for step,n,h in sorted(cases):
        a,b = reference[step-1],reference[step]
        r = states[step,n,h]
        dt = math.fsum([b["time_s"],-a["time_s"],b["time_lo_s"],-a["time_lo_s"]])
        require(r["k"]==139 and r["time"]==b["time_s"] and r["time_lo"]==b["time_lo_s"],
                "Wrong face or endpoint")
        accepted = [s for s in substeps if key(s)==(step,n,h)]
        require([s["i"] for s in accepted]==list(range(1,n+1)) and
                all(s["k"]==139 and s["dt"]==dt/n for s in accepted),"Mismatched time partition")
        c = states[step,n,0.]
        if h==0:
            require(c["dUi"]==c["dUo"]==0 and c["Ti0"]==a["inner_K"] and c["To0"]==a["outer_K"],
                    "Changed initial control")
            if n==1:
                require(c["Ti"]==b["inner_K"] and c["To"]==b["outer_K"],"Changed accepted control")
            if step==69:
                control = [s for s in energy if s["bins"]==n]
                for trial,saved in zip(accepted,control,strict=True):
                    require(all(trial[k]==saved[k] for k in
                                ("escaped_erg","imbalance","flux_work","src_net","dE_tot")),
                            "Changed H₂ escape or whole-domain energy ledger")
                subset = [s for s in stages if s["bins"]==n and s["shell"]==139]
                # The independent reduction multiplies by dt before
                # adding stages. Allow one ulp per product and sum on
                # either evaluation path. These stage powers are positive.
                transferred = sum(s["across_face_erg"] for s in subset)
                require(len(subset)==n and subset[-1]["end_K"]==c["Ti"] and
                        sum(s["net_convection_erg"] for s in subset)==c["inner"] and
                        abs(transferred-c["face"])<=8*math.ulp(transferred),
                        "Disagreement with archived TR-BDF2 quadrature")
        elif h>0:
            gains = reduce_pair(states[step,n,-h],c,r)
            yield dict(step=step,n=n,h=h,dt_s=dt,initial_fixed_speed_dt=frozen[step-1,h]*dt,**gains)


if __name__=="__main__":
    result = list(reduce_trials(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(result[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
