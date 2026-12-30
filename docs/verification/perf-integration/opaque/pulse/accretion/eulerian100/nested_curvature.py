"""Test how interpolation changes a common-clock grid comparison."""
import csv
from pathlib import Path
import sys

from nested_clock import bracket, common, compare, elapsed, history


def quadratic(a,b,c,f,g):
    # Time coordinates 0,1,g. Use differences to preserve constant profiles.
    if not (0<f<1 and (g<0 or g>1)):
        raise ValueError("need an interior time and an exterior control")
    out = []
    for left,right,extra in zip(a,b,c,strict=True):
        if left[0]!=right[0] or right[0]!=extra[0]:
            raise ValueError("different shell boundaries")
        out.append(tuple(x+f*(y-x)+f*(f-1)*((z-x)/g-(y-x))/(g-1)
                         for x,y,z in zip(left,right,extra,strict=True)))
    return out


def audit(parent,trial,step):
    t = history(parent)
    i,j,f = bracket(t,history(trial)[step])
    if i==0 or i==j or j+1>=len(t):
        raise ValueError("need both neighboring times")
    left,right = [common(parent,k,209) for k in (i,j)]
    fine = common(trial,step,233)
    for k in (i-1,j+1):
        g = elapsed(t[k],t[i])/elapsed(t[j],t[i])
        ref = quadratic(left,right,common(parent,k,209),f,g)
        for region,name,zone,delta,_ in compare(ref,ref,fine,0.):
            yield step,i,j,k,f,region,name,zone,delta


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("trial left right extra fraction region quantity zone delta".split())
    for row in audit(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])):
        writer.writerow([v if isinstance(v,str) else f"{v:.12g}" for v in row])
