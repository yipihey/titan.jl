"""Check directional IR and the face of largest flux change on nested time grids."""
import argparse
import csv
from decimal import Decimal,localcontext
from pathlib import Path
import sys

from check_cloud_retry_window import path
from check_native_cloud_lw import require
from cloud_ray_balance import ray_grid,history,energy_pairs
from compare_cloud_states import read


def report(initial,proposed,nested,face=None):
    cfg,r,bath,grid=ray_grid(path(initial,0))
    def state(root,step):
        file=path(root,step)
        header,t,x=read(file,precise=True)
        require(header==cfg and x["r"]==r,"IR grid or configuration changed")
        rays=history(file,len(grid))
        low,pairs=energy_pairs(bath,grid,rays,x["E_1"],x["ir_lo"])
        return t,x,rays,pairs,low
    records=[("original",state(proposed/"window",196)),
             ("full",state(proposed/"trial",195))]
    for name,steps in (("matched",2),("half",4),("quarter",8)):
        records.append((name,state(nested/name,194+steps)))
    # Pin the same physical face for cross-method comparisons. Otherwise
    # select the peak change between the two finest time grids.
    if face is None:
        a,b=[x[1][1]["F_1"] for x in records[-2:]]
        face=max(range(len(a)),key=lambda j:abs(a[j]-b[j]))
    require(0<face<len(grid),"Expected interior flux difference")
    for label,(t,x,c,pairs,low) in records:
        require(t==records[0][1][0],"Different endpoint")
        for k in (face-1,face):
            def direction(d):
                return bath/2+sum(w*(c[d][i]+c[d+2][i]) for i,w in grid[k])
            inward,outward=direction(0),direction(1)
            scalar,angular=pairs[k]
            yield dict(case=label,face=face,r_cm=r[face],flux=x["F_1"][face],
                       shell=k+1,T=x["T"][k],scalar=float(scalar),angular=float(angular),
                       inward=float(inward),outward=float(outward),
                       gap=float((scalar-angular)/scalar),minimum_ray=float(low))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("initial",type=Path)
    parser.add_argument("proposed",type=Path)
    parser.add_argument("nested",type=Path)
    parser.add_argument("--face",type=int,help="Interior face, counting the origin as zero")
    args=parser.parse_args()
    with localcontext() as context:
        context.prec=80
        rows=list(report(**vars(args)))
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
