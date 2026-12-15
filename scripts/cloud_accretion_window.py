"""Split the change of an accretion diagnostic into mass flow and face selection.

Usage: cloud_accretion_window.py CHECKED_SURFACE_DIR STEP STEP [STEP ...]
Use the fixed-grid endpoint replay checked by test/check_cloud_surface.py.
The first sample sets the initial face. All later samples contribute one
interval ending at that sample. Mass differences include any solver error.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_boundary_work import records
from abn02_compare import YEAR


def intervals(directory,bounds):
    if len(bounds)<2 or any(a>=b for a,b in zip(bounds,bounds[1:])):
        raise ValueError("Expected increasing step boundaries")
    def index(name,keys):
        table = {}
        for row in records(directory/name):
            k = int(row["step"])
            if bounds[0]<=k<=bounds[-1]:
                key = tuple(int(row[field]) for field in keys)
                if key in table:
                    raise ValueError(f"Duplicate {key} in {name}")
                table[key] = row
        return table
    surface = index("surface.csv",["step"])
    faces = index("faces.csv",["step","face"])
    for start,stop in zip(bounds,bounds[1:]):
        samples = [surface[k,] for k in range(start,stop+1)]
        dt = [float(row["dt_s"]) for row in samples[1:]]
        duration = math.fsum(dt)
        if not all(0<h<math.inf for h in dt):
            raise ValueError("Invalid duration")
        for which,mass in (("core","M_hydrostatic"),("edge","M_surface")):
            ids = [int(row[which]) for row in samples]
            if min(ids)<1:
                raise ValueError(f"Missing {which} in requested interval")
            def enclosed(k,i):
                entry = faces[k,i]
                radius = float(entry["radius_cm"])
                if not 0<radius<math.inf or radius!=float(faces[start,i]["radius_cm"]):
                    raise ValueError(f"Moving radius at step {k}")
                value = float(entry["mass_sun"])
                if not math.isfinite(value):
                    raise ValueError("Nonfinite enclosed mass")
                return value
            selected = [enclosed(start+j,i) for j,i in enumerate(ids)]
            if selected!=[float(row[mass]) for row in samples]:
                raise ValueError("Diagnostic disagrees with selected faces")
            # Intermediate point is the final mass at the *previous*
            # selected radius. The two differences telescope identically.
            old = [enclosed(start+j+1,i) for j,i in enumerate(ids[:-1])]
            flow = [a-b for a,b in zip(old,selected[:-1],strict=True)]
            moves = [a-b for a,b in zip(selected[1:],old,strict=True)]
            change = selected[-1]-selected[0]
            at_start = enclosed(stop,ids[0])-selected[0]
            at_end = selected[-1]-enclosed(start,ids[-1])
            yield dict(start=start,stop=stop,diagnostic=which,duration_s=duration,
                       first_face=ids[0],last_face=ids[-1],
                       face_changes=sum(a!=b for a,b in zip(ids,ids[1:])),
                       initial_sun=selected[0],final_sun=selected[-1],change_sun=change,
                       previous_radius_gain_sun=math.fsum(flow),selection_sun=math.fsum(moves),
                       absolute_selection_sun=math.fsum(map(abs,moves)),
                       fixed_initial_radius_gain_sun=at_start,fixed_final_radius_gain_sun=at_end,
                       previous_radius_mean_sun_yr=math.fsum(flow)*YEAR/duration,
                       apparent_mean_sun_yr=change*YEAR/duration)


if __name__=="__main__":
    for i,row in enumerate(intervals(Path(sys.argv[1]),list(map(int,sys.argv[2:])))):
        if not i:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
