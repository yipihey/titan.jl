"""Cross-check the first-shell chemistry and convective power with explorer data.

python3 -B test/check_central_replay.py REPORT FIRST LAST
"""
import csv
import math
from pathlib import Path
import sys


def verify(root, first, last):
    def rows(name):
        with (root / (name+".csv")).open() as file:
            yield from csv.DictReader(file)

    # One Float32 spacing at unity covers round-to-nearest and double
    # precision conversions. Compare powers before dividing by shell mass.
    spacing = 2**-23
    if not 1 <= first <= last:
        raise ValueError("Need accepted steps")
    histories = map(rows, ("cloud_acoustics","balance","cloud_chemistry","enthalpy","convection"))
    for step,a,b,c,d,e in zip(range(first,last+1), *histories, strict=True):
        if (any(int(r["step"]) != step or float(r["time_s"]) != float(a["time_s"])
                for r in (a,b,c,d,e)) or c["zone"] != e["zone"] or e["zone"] != "1"
                or d["face"] != "1" or float(d["radius_cm"]) != float(e["r_outer_cm"])):
            raise ValueError(f"Different steps or shells at {step}")
        if (float(b["xH2"]) != float(c["xH2"]) or
                any(float(r[k]) != float(a[k]) for r in (c,e) for k in ("rho","T_K"))):
            raise ValueError(f"Different central states at {step}")
        chemistry = float(e["chemical_dxH2_s"])
        net = 2*float(c["net"])/float(c["nH_tot"])
        if (not math.isclose(chemistry,net,rel_tol=spacing)
                or chemistry != float(b["chemistry_s"])
                or float(e["mix_dxH2_s"]) != float(b["mixing_s"])):
            raise ValueError(f"Different molecular sources at {step}")
        power = 4*math.pi*float(d["radius_cm"])**2 * float(e["F_conv"])
        heating = -power/float(e["dm_g"])
        if not (abs(power-float(d["power_erg_s"])) <= float(d["error_erg_s"])
                and math.isclose(heating,float(a["conv_erg_g_s"]),rel_tol=spacing)):
            raise ValueError(f"Different heat transport at {step}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
