"""Validate a fixed-grid --convection refinement against the saved first-face replay.

python3 -B test/check_cloud_convection.py REFINE_DIR REPLAY_CSV > transport.csv
python3 -B test/check_cloud_convection.py REFINE_DIR --run RUN > transport.csv
The second form compares the original step to its checkpoint and profile.
"""
import argparse
import csv
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_chemistry import measure
from cloud_central_h2 import profile_terms
from compare_cloud_forces import snapshot


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


# The points are at (2-sqrt(2))/2 and 1. Integrating the line through
# them gives weights 1/sqrt(2) and 1-1/sqrt(2).
WEIGHT = 1/math.sqrt(2)
STAGES = (("tr", WEIGHT), ("end", 1-WEIGHT))


def tracer_balance(rows):
    """Reduce the conserved m*xH₂ and gas mass rows across one common interval."""
    first = rows[0]
    m0, x0 = m, x = float(first["initial_g"]), float(first["initial_x"])
    if not (0 < m < math.inf and 0 <= x <= 1):
        raise ValueError("Invalid initial mass or abundance")
    mass, carried, mixing, chemistry = [], [], [], []
    for row in rows:
        if float(row["initial_g"]) != m or float(row["initial_x"]) != x:
            raise ValueError("Discontinuous tracer history")
        m, x = float(row["final_g"]), float(row["final_x"])
        dt = float(row["dt_used"])
        if not (0 < m < math.inf and 0 <= x <= 1 and 0 < dt < math.inf):
            raise ValueError("Invalid mass, abundance or duration")
        for stage, weight in STAGES:
            h = dt*weight
            incoming = h*float(row[stage+"_in_g_s"])
            mass.append(incoming)
            carried.append(incoming*float(row[stage+"_face_x"]))
            mixing.append(h*float(row[stage+"_mix_g_s"]))
            chemistry.append(h*float(row[stage+"_chem_g_s"]))
    dm, adv, mix, chem = map(math.fsum,(mass,carried,mixing,chemistry))
    # Use one reference abundance across all substeps, so partitioning
    # the interval does not change the definition of advective dilution.
    mass_gap = m-m0-dm
    tracer_gap = math.fsum((m*x,-m0*x0,-adv,-mix,-chem))
    result = dict(delta_x=x-x0,advection_x=(adv-x0*dm)/m,mixing_x=mix/m,
                  chemistry_x=chem/m,mass_gap_g=mass_gap,tracer_gap_g=tracer_gap,
                  closure_x=(tracer_gap-x0*mass_gap)/m)
    if not all(map(math.isfinite,result.values())):
        raise ValueError("Nonfinite H₂ budget")
    return result


def check_step(row, radius):
    """Reconstruct the inner-shell energy from signed fluxes in cgs."""
    dt = float(row["dt_used"])
    if not 0 < dt < math.inf or float(row["from_s"])+dt != float(row["time_s"]):
        raise ValueError("Inconsistent substep clock")
    area = 4*math.pi*radius*radius
    powers = []
    for stage, factor in STAGES:
        flux = float(row[stage+"_flux"])
        power = float(row[stage+"_power"])
        if not math.isfinite(power) or -area*flux != power:
            raise ValueError("Inconsistent first-face power")
        powers.append(factor*power)
    heat = float(row["convective_heat_erg"])
    # Both independently derived weights round to the values of the
    # solver coefficients in Float64. Keep the same multiplication order.
    if not math.isfinite(heat) or dt*(powers[0]+powers[1]) != heat:
        raise ValueError("Inconsistent stage integral")
    return heat


def replay_endpoint(reference, step, row):
    original, = (r for r in read(reference) if r["step"] == step and r["zone"] == "1")
    radius = float(original["r_outer_cm"])
    for field, saved in (("end_flux","F_conv"),("end_w","w"),("end_loss","loss"),("end_sup","sup")):
        if float(row[field]) != float(original[saved]):
            raise ValueError(f"Endpoint replay mismatch in {field}")
    if "initial_g" in row:
        m = float(original["dm_g"])
        if (float(row["final_g"]) != m or
                float(row["end_mix_g_s"]) != -float(original["h2_tracer_g_s"]) or
                float(row["end_chem_g_s"]) != m*float(original["chemical_dxH2_s"])):
            raise ValueError("Endpoint tracer replay mismatch")
    return radius, float(original["time_s"])


def profile_endpoint(root, step, row):
    snap = snapshot(root, int(step))
    m, state, frame = snap.mass[0], snap.state, snap.frame
    if not snap.config["convection"]["enabled"]:
        raise ValueError("Expected active convection")
    local = measure(frame,dict(step=step,t_s=snap.time,dt_s=row["dt_used"]),state,0)
    rates = profile_terms(state,frame["cv_Dmix"][0],local["net"],local["nH_tot"])
    for name, value in (("end_w",state["w"][1]),("final_g",m),("final_x",rates["xH2"])):
        if float(row[name]) != value:
            raise ValueError(f"Different checkpoint {name}")
    for field, value in (("cv_sup",float(row["end_sup"])/2),
                         ("cv_heat",float(row["end_power"])/m)):
        rounded, = struct.unpack("<f",struct.pack("<f",value))
        if frame[field][0] != rounded:
            raise ValueError(f"Different profile {field}")
    mix = float(row["end_mix_g_s"])/m
    chem = float(row["end_chem_g_s"])/m
    if not (abs(mix-rates["mixing_s"])+abs(chem-rates["chemistry_s"]) <= rates["profile_error_s"]):
        raise ValueError("Endpoint tracer rates differ from profile")
    return state["r"][1], snap.time


def verify(directory, reference, *, run=False):
    results = read(directory/"resolution.csv")
    substeps = read(directory/"substeps.csv")
    rows = read(directory/"convection.csv")
    step = results[0]["step"]
    endpoint = profile_endpoint if run else replay_endpoint
    radius, stop = endpoint(reference,step,rows[0])
    if not 0 < radius < math.inf or results[0]["bins"] != "1" or results[0]["accepted"] != "1":
        raise ValueError("Expected a physical radius and a single baseline step")
    tracer = "initial_g" in rows[0]  # Heat-only replays predate the tracer data.
    for a,b in zip(rows,substeps,strict=True):
        if any(a[k] != b[k] for k in ("step","bins","bin","from_s","time_s","dt_used")):
            raise ValueError("Different transport and solver histories")
    previous = offset = 0
    start = float(rows[0]["from_s"])
    for result in results:
        n = int(result["bins"])
        if (n <= previous or int(result["accepted"]) < n or result["step"] != step
                or float(result["time_s"]) != stop):
            raise ValueError("Unmatched reference interval")
        previous = n
        t = start
        energies = []
        for _ in range(int(result["accepted"])):
            row = rows[offset]
            offset += 1
            if row["step"] != step or int(row["bins"]) != n or float(row["from_s"]) != t:
                raise ValueError("Missing or reordered step")
            energies.append(check_step(row,radius))
            t = float(row["time_s"])
        if t != stop:
            raise ValueError("Incomplete interval")
        extra = {}
        if tracer:
            interval = rows[offset-len(energies):offset]
            if any(interval[0][k]!=rows[0][k] for k in ("initial_g","initial_x")) or (
                    float(row["final_x"]) != float(result["xH2"])):
                raise ValueError("Inconsistent tracer endpoints")
            extra = tracer_balance(interval)
        yield dict(step=step,bins=n,accepted=len(energies),time_s=t,
                   final_flux_erg_cm2_s=row["end_flux"],heat_erg=math.fsum(energies),
                   sum_abs_step_heat_erg=math.fsum(map(abs,energies)),**extra)
    if offset != len(rows):
        raise ValueError("Unreported substeps")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("replay",nargs="?",type=Path)
    source.add_argument("--run",type=Path)
    args = parser.parse_args()
    data = list(verify(args.directory,args.run or args.replay,run=args.run is not None))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
