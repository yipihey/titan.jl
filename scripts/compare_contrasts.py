"""Map the first-face flux comparisons to a common density response scale."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if float(row.get("zone",1)) == 1 and int(float(row["step"])) >= 310:
                yield {k:float(v) for k,v in row.items() if v and v!="missing"}


def compare(face,acoustic):
    sources = [face,acoustic/"acoustics.csv",acoustic/"trial.csv",acoustic/"pressure.csv",
               acoustic/"adiabat_trial.csv",acoustic/"thermal/phase/after/history.csv",
               acoustic/"geometry/widths.csv",acoustic/"balance.csv"]
    for i,(r,t,o,p,a,z,m,b) in enumerate(zip(*map(read,sources),strict=True),310):
        if not all(x["step"]==i for x in (r,t,o,p,a,z,m,b)) or not (
                r["time_s"]==t["time_s"]==o["time_s"]==b["time_s"] and
                r["flux"]==b["flux"]==p["flux_eq"] and o["flux"]==p["flux_eq_face"]):
            raise ValueError(f"Different input states at step {i}")
        factor = r["delta"]/(r["rho"]*r["cp"]*r["T"]*r["speed"])
        # The response scale is deliberately fixed to the pilot, even
        # when the alternative calculation changes a thermodynamic input.
        yield dict(step=i,rate=t["dlnT_per_crossing"],pilot=r["deficit"],
                   face=factor*o["flux"],harmonic=factor*p["flux_eq_harm"],
                   first_law=factor*a["flux"],complex=factor*z["flux"],
                   mass_width=factor*m["flux_mass_width"],efficiency=factor*b["at_speed_flux"])


if __name__ == "__main__":
    data = list(compare(*map(Path,sys.argv[1:])))
    if len(data)!=68 or not all(math.isfinite(x) for r in data for x in r.values()):
        raise ValueError("Expected all 68 finite comparisons")
    writer = csv.DictWriter(sys.stdout,fieldnames=list(data[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
