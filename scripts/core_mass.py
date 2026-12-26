"""Separate transport inside today's slow core from changes in selected face."""
import csv
from itertools import groupby
from math import log
from pathlib import Path
import sys

from graded_ledger import read
from graded_surface import audit


def split(root,folder):
    history = iter(audit(root,folder))
    profiles = groupby(read(folder/"zones.csv"),key=lambda r:int(r["step"]))
    with (folder/"criterion.csv").open() as f:
        criteria = list(csv.DictReader(f))
    previous = old = surface = prior = None
    for (step,group),row in zip(profiles,criteria,strict=True):
        zones = list(group)
        n = int(row["j_hydrostatic"])-1
        mass = float(row["M_hydrostatic"])
        face = int(row["j_surface"])-1 if row["has_protostar"]=="true" else None
        if face is not None and (not 0<face<len(zones) or zones[face-1]["m"]!=float(row["M_surface"])):
            raise ValueError("Invalid surface")
        if not (step==int(row["step"]) and 0<n<len(zones) and zones[n-1]["m"]==mass
                and zones[n-1]["r"]==float(row["R_hydrostatic"])):
            raise ValueError("Invalid slow core")
        if previous is not None:
            h = next(history)
            earlier = previous[n-1]["m"]
            if h["step"]!=step or h["mass_rate"]!=log(mass/earlier)*h["tff"]/h["dt"]:
                raise ValueError("Unexpected rate or clock")
            # The separate surface diagnostic uses the larger radius.
            # Require direct measurements in both snapshots.
            surface_flow = surface_shift = None
            if face is not None and surface is not None:
                j = max(face,surface)-1
                radius = zones[j]["r"]
                if all(radius in (float(r["R_surface"]),float(r["R_accretion_shock"]))
                       for r in (prior,row)):
                    surface_flow = zones[j]["m"]-previous[j]["m"]
                    surface_shift = (zones[face-1]["m"]-zones[j]["m"])-(previous[surface-1]["m"]-previous[j]["m"])
            yield dict(step=step,n=n,r=zones[n-1]["r"],mass=mass,change=mass-old,
                       flow=mass-earlier,shift=earlier-old,dt=h["dt"],tff=h["tff"],
                       growth=h["mass_rate"],density_rate=h["density_rate"],
                       pressure=h["pressure"],net=h["net"],loading=h["loading_rate"],
                       rho=h["rho"],T=h["T"],surface=face,surface_mass=row["M_surface"],
                       surface_flow=surface_flow,surface_shift=surface_shift)
        previous,old,surface,prior = zones,mass,face,row
    if next(history,None) is not None:
        raise ValueError("Trailing intervals")


if __name__=="__main__":
    data = list(split(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
