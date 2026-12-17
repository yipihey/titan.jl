"""Offline HD exchange sensitivity with fixed H, H+, H2 and temperature.

Use the pool exported by test/check_cloud_exchange.jl and the published
supplement checked by hd_partition.py. All runs keep D + H+ exchange fixed.
"""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys

from hd_partition import partitions, ratios


def stationary(a,b,c,d,e,f,u,v):
    """Solve for D⁺ first. D↔HD has exchange e,f and association u,v."""
    if min(a,b,c,d,e,f,u,v)<=0:
        raise ValueError("Expected positive rates")
    # D+ = (a D + d HD)/(b+c). Reinsert into the HD equation.
    hd = (a*c/(b+c)+e+u)/(d*b/(b+c)+f+v)
    ion = (a+d*hd)/(b+c)
    total = 1+ion+hd
    return 1/total,ion/total,hd/total


def response(row,targets):
    """Compare stationary abundances and signed H₂ loss per cm³ per second."""
    step = int(row["step"])
    # Exact arithmetic on the saved Float64 inputs avoids subtracting
    # nearly equal forward and reverse currents in machine precision.
    r = {k:Fraction(float(x)) for k,x in row.items()}
    a,b,c,d,e,f,u,v = (r[k] for k in "abcdefuv")
    n = r["nD_tot"]
    if min(n,r["nH"],r["nH2"],r["K2"],r["KD"])<=0:
        raise ValueError("Invalid density or dissociation constant")

    def evaluate(label,anchor,C,D,E,F,V):
        atom,ion,hd = stationary(a,b,C,D,E,F,u,V)
        neutral = n*(E*atom-F*hd)
        ionic = n*(C*ion-D*hd)
        current = n*(V*hd-u*atom)
        if neutral+ionic!=current or atom+ion+hd!=1 or a*atom-b*ion!=ionic/n:
            raise ValueError("Stationary balance failed")
        return dict(step=step,T_K=float(r["T"]),target=label,anchor=anchor,
                    Q_assoc=float(u*r["K2"]/(V*r["nH"])),
                    Q_neutral=float(E*r["nH"]/(F*r["nH2"])),
                    Q_ion=float(a*C*r["nH"]/(b*D*r["nH2"])),
                    xD=float(atom),xDp=float(ion),xHD=float(hd),
                    neutral=float(neutral),ionic=float(ionic),h2_loss=float(current))

    native = evaluate("native","none",c,d,e,f,v)
    # The Julia cofactor sum has positive terms. Allow a spacing for
    # each of its products and additions, plus division. The reported
    # current can cancel, so check it on its two-term gross scale.
    gross = float(n*(u+v))
    if (abs(native["xHD"]-float(r["steady_HD"]))>16*math.ulp(1.)
            or abs(native["h2_loss"]-float(r["current"]))>16*math.ulp(gross)):
        raise ValueError("Julia and rational stationary solutions disagree")
    yield native
    for name,target in targets.items():
        q = Fraction(target)
        # All three paths have the same concentration quotient at
        # hydrogen equilibrium. Do not impose equilibrium on the saved H₂.
        ratio = q*r["nH2"]/r["nH"]
        reverse = u*r["K2"]/(q*r["nH"])
        yield evaluate(name,"forward",c,c*a/(ratio*b),e,e/ratio,reverse)
        yield evaluate(name,"reverse",d*ratio*b/a,d,f*ratio,f,reverse)


def series(pool,tables):
    with pool.open() as stream:
        for row in csv.DictReader(stream):
            targets = dict(zip(("association","helmholtz","thermal"),
                               ratios(tables,float(row["T"])),strict=True))
            yield from response(row,targets)


if __name__=="__main__":
    rows = list(series(Path(sys.argv[1]),partitions(Path(sys.argv[2]))))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
