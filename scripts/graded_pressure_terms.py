"""Compare Run 108 minus Run 107 pressure accelerations at common density."""
import csv
import math
from pathlib import Path
import struct
import sys

from compare_line_profiles import write_table
from graded_pressure_projection import bracket

TERMS = ("density","temperature","composition","field","turbulent","total")


def differences(folder):
    with (folder/"infall.csv").open() as f:
        history = {(int(x["nz"]),int(x["step"]),int(x["face"])):x for x in csv.DictReader(f)}
    samples = {}
    with (folder/"pressure_terms.csv").open() as f:
        for x in csv.DictReader(f):
            key = int(x["nz"]),int(x["step"]),int(x["face"])
            ref = history[key]
            if (key in samples or float(x["radius"])!=float(ref["r_cm"]) or
                    struct.pack("f",float(x["total"]))!=struct.pack("f",float(ref["pressure"]))):
                raise ValueError("Pressure differs from the saved face")
            samples[key] = dict(nH=float(ref["nH"]),step=key[1],
                                **{k:float(x[k]) for k in TERMS})
    for target in (1e22,1.4e22,2e22):
        for face in range(1,9):
            def matched(nz):
                a,b,w = bracket([x for (z,_,j),x in samples.items() if z==nz and j==face],target)
                return {k:a[k]+w*(b[k]-a[k]) for k in TERMS}
            coarse,fine = matched(137),matched(209)
            delta = {k:fine[k]-coarse[k] for k in TERMS}
            closure = math.fsum(delta[k] for k in TERMS[:-1])-delta["total"]
            yield dict(nH=target,face=face,**delta,closure=closure)


if __name__ == "__main__":
    write_table(sys.stdout,list(differences(Path(sys.argv[1]))))
