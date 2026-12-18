"""Recover the outward incident intensities at the last matched IR face."""
from decimal import localcontext
from pathlib import Path
import sys

from check_matched_stages import stages
from check_radiation_trace import C2
from cloud_ledger_balance import consistent
from cloud_spectrum import check
from compare_projection_window import records, save


def incident(root,folder,observer,finish):
    output = []
    seq = list(records(folder/"4/sequence.csv"))
    check(len(seq)==4,"Need the four-step replay")

    def observe(surface,cells):
        if surface["parts"]!=4:
            return None
        face = int(max(m["k"] for m in cells if m["tie"]<1))+1
        s = int(surface["seq"])
        theta = surface["theta"]
        dt = float(seq[s-1]["dt_s"])
        seconds = surface["seconds"]
        consistent(seconds,dt*(1-C2 if theta==.5 else C2),dt,4)
        check(1<face<len(cells)+1,"Expected an exterior angular region")

        def at_face(ray,j,total):
            if j==face:
                output.append(dict(seq=s,theta=theta,seconds=seconds,bath=surface["bath"],
                                   face=face,ray=ray,total=total))
        return at_face

    with localcontext() as ctx:
        ctx.prec = 90
        check(len(list(stages(root,folder,observer,finish,observe=observe)))==14,
              "Missing accepted stage")
    face, = {x["face"] for x in output}
    check([(x["seq"],x["theta"],x["ray"]) for x in output]==[
        (s,t,i) for s in range(1,5) for t in (.5,1.) for i in range(1,face)],
        "Moving interface or incomplete incidence")
    return output


if __name__=="__main__":
    root,folder,observer,path = map(Path,sys.argv[1:5])
    save(path,incident(root,folder,observer,int(sys.argv[5])))
