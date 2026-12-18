"""Split the observed change of group 2 atomic power into populations and rates."""
from fractions import Fraction
from itertools import groupby
from math import fsum
from pathlib import Path
import sys

from check_formation_group2 import numeric
from check_formation_transport import closure
from cloud_spectrum import check
from compare_projection_window import save


def transition(row):
    """Use exact arithmetic on recorded binary64 inputs for both endpoints."""
    def power(pop,light,number):
        def f(key):
            return number(row[key])
        return f("photon")*f("rate")*(
            f(pop+"upper")*(1+f(light+"stim"))
            - f(pop+"lower")*f("ratio")*f("atten")*f(light+"absorb"))
    for prefix in ("","next_"):
        check(power(prefix,prefix,float)==row[prefix+"dL"],"Line power does not reproduce")
    x = power("","",Fraction)
    y = power("next_","",Fraction)
    z = power("next_","next_",Fraction)
    # Order the two changes explicitly. Light includes the cross term.
    actual = Fraction(row["next_dL"])-Fraction(row["dL"])
    return actual,y-x,z-y,actual-(z-x)


def stage(key,points,lines):
    base,trial = points[:2]
    check((base["trial"],trial["trial"])==("base","local"),"Missing local test")
    name,step,j,k = key
    V = base["V"]
    delta = (trial["lines"]-base["lines"])*V
    sums = []
    for row in lines:
        check(row["y"]==base["lines"] and row["z"]==trial["lines"],"Changed source")
        alpha = (row["Z"],row["kind"],row["nl"],row["nu"])==(1,1,2,3)
        sums.append((alpha,*transition(row)))
    def total(i,only_alpha=False):
        return V*float(sum(s[i] for s in sums if not only_alpha or s[0]))
    measured,pop,field,rounded = (total(i) for i in range(1,5))
    # The stored sum includes unchanged lines and rounding of each add.
    reduction = delta-measured
    closure([pop,field,rounded,reduction,-delta],fsum(map(abs,(pop,field,rounded,reduction,delta))))
    check(lines or delta==0,"Changed source without transitions")
    return dict(name=name,step=int(step),j=int(j),k=int(k),changed_inputs=len(lines),
                delta=delta,alpha=total(1,True),alpha_pop=total(2,True),alpha_light=total(3,True),
                populations=pop,field=field,arithmetic=rounded,accumulation=reduction)


def changes(root):
    def key(row):
        return tuple(row[f] for f in ("name","step","j","k"))
    groups = {}
    for r in numeric(root/"atomic.csv"):
        groups.setdefault(key(r),[]).append(r)
    for ident,points in groupby(numeric(root/"stage"/"response.csv"),key):
        yield stage(ident,list(points),groups.pop(ident,[]))
    check(not groups,"Extra transition records")


if __name__=="__main__":
    root,out = map(Path,sys.argv[1:])
    save(out,changes(root))
