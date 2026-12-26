"""Offline sensitivity of the conditional ion balance to charge exchange.

Compare the analytic fits with Table 1 of Savin (2002), present results,
https://arxiv.org/pdf/astro-ph/0109356. The three temperatures bracket
all captured T. The last digit probes printed precision only.
"""
import csv
from decimal import Decimal, localcontext
from pathlib import Path
import sys

from graded_ions import pairs, solve_pair

TABLE = ((25000, 114, 114), (30000, 122, 123), (35000, 130, 130))
UNIT = Decimal("1e-10")
DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/dissociation/core"


def tabulated(T, mode):
    if mode not in ("linear", "log", "low_ratio", "high_ratio"):
        raise ValueError(mode)
    for (t0, *start), (t1, *end) in zip(TABLE, TABLE[1:]):
        if t0 <= T <= t1:
            rates = []
            for a, b, sign in zip(start, end, (1,-1)):
                if mode == "log":
                    f = (T/t0).ln() / (Decimal(t1)/t0).ln()
                    value = a*((Decimal(b)/a).ln()*f).exp()
                else:
                    value = a+(b-a)*(T-t0)/(t1-t0)
                    if mode in ("low_ratio","high_ratio"):
                        value += Decimal(sign if mode=="high_ratio" else -sign)/2
                rates.append(UNIT*value)
            return rates
    raise ValueError("Temperature outside the tabulated bracket")


def compare(pair, mode):
    with localcontext() as ctx:
        ctx.prec = 80
        changed = []
        for r in pair:
            fwd, rev = tabulated(r["T"],mode)
            changed.append(dict(r,k50=fwd,k51=rev))
        ref, alt = solve_pair(pair,80), solve_pair(changed,80)
        results = []
        for r, u, before, after in zip(pair, changed, ref, alt):
            ratio = r["d_over_h"]
            # Reconstruct atomic H flux at the solved evaluation point.
            def net(result):
                x = (1-r["theta"])*r["old_H"]+r["theta"]*result["H"]
                return r["ion"]*(1-r["h2"]-ratio*r["xHD"]-x)-r["rec"]*x
            dh = after["H"]-before["H"]
            dd = after["D"]-before["D"]
            results.append(dict(theta=r["theta"], T=r["T"], fit=r["k50"]/r["k51"],
                       table=u["k50"]/u["k51"], delta_H=dh, delta_D=dd,
                       eval_H=r["theta"]*dh, eval_D=r["theta"]*dd,
                       relative_D=r["theta"]*dd/r["xDp"],
                       delta_charge=dh+ratio*dd, net_H=net(before), trial_H=net(after),
                       error_H=after["error_H"], error_D=after["error_D"]))
        return results


def report():
    writer = None
    for grid in ("coarse","fine"):
        for key, pair in pairs(DATA/grid/"ions.csv"):
            for mode in ("linear","log","low_ratio","high_ratio"):
                for row in compare(pair,mode):
                    if writer is None:
                        writer = csv.writer(sys.stdout,lineterminator="\n")
                        writer.writerow(("nz","step","bins","bin","k","mode",*row))
                    writer.writerow((*key,mode,*map(float,row.values())))


if __name__ == "__main__":
    report()
