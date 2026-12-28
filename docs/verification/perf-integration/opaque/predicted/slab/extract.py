"""Combine the archived frozen opacity rows with the checkpoint geometry."""
import csv
import math
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_states import read, shell_volume


def extract(checkpoint):
    parent = Path(__file__).resolve().parent.parent
    with (parent/"baseline/inputs.csv").open() as f:
        expected = next(r["start"] for r in csv.DictReader(f) if r["step"]=="5325")
    if file_digest(checkpoint)!=expected:
        raise ValueError("Expected archived step 5324")
    state = read(checkpoint,include_h2=False)[2]
    r = state["r"]
    with (parent/"frozen.csv").open() as f:
        for row in csv.DictReader(f):
            k = int(row["k"])-1
            if row["variant"]!="archive" or k not in (121,122):
                continue
            if state["T"][k]!=float(row["T"]):
                raise ValueError("Temperature mismatch")
            col = state["rho"][k]*shell_volume(r[k],r[k+1])/(4*math.pi*r[122]**2)
            chi = float(row["chi_m"])
            yield (k+1,row["g"],col,chi,chi*col/2,chi*state["rho"][k]*(r[k+1]-r[k]),
                   float(row["sig_s"])/chi)


if __name__=="__main__":
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow("k,g,column,chi,half_depth,radial_depth,scattering_fraction".split(","))
    out.writerows(extract(Path(sys.argv[1])))
