"""Separate grouped HD from atomic lines below the emission fits' lower limit.

Usage: check_cold_hd.py RUN PIN GROUPS_DIR CATALOG FIRST LAST ZONE
Input rates are per gram, positive for heating. No corrected rate is used.
"""
import csv
import math
from pathlib import Path
import sys
import tomllib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_boundary_work import records
from cloud_hd_opacity import gas, group_balance
from cloud_hd_spectrum import hd_fit, K, ladder, lte
from cloud_prefix import pinned_provenance
from compare_cloud_states import read


def bath_limit(lines, bath):
    """Absorption per HD molecule in a prescribed Planck field, erg/s.

    Each lower level has one upward transition on this ladder. Any
    population average is at most the largest term. Dropping downward
    contributions can only increase net radiative heating.
    """
    assert bath > 0
    return max(K*gap*A*(g/(g-2))/math.expm1(gap/bath) for _,g,gap,A in lines)


def audit(run, pin, folder, catalog, first, last, zone):
    cfg = tomllib.loads((run/"config.toml").read_text())
    assert cfg["microphysics"]["include_h2_ali"] and 1 <= first <= last and zone > 0
    edge = cfg["radiation"]["edges_ev"][0]
    bc = tomllib.loads((run/"boundary.toml").read_text())
    assert bc["rad_outer"] == "cmb"
    bath = bc["T_rad_outer"]
    lines = ladder(catalog)
    upper = bath_limit(lines,bath)
    steps = range(first,last+1)
    pinned_provenance(run,pin,steps)
    def select(name):
        for row in records(folder/name):
            if int(row["zone"]) == zone and int(row.get("group",1)) == 1:
                yield {k:float(v) for k,v in row.items()}
    for step,r,e in zip(steps,select("groups.csv"),select("energy.csv"),strict=True):
        _,time,s = read(run/"ck"/f"ck_{step:09d}.h5")
        T,nH,nHD = gas(s,zone-1)
        rho = s["rho"][zone-1]
        E = s["E_1"][zone-1]
        assert r["step"] == e["step"] == step and r["time_s"] == e["time_s"] == time
        assert 0 < T < 10 and T == r["T"] == e["T_K"] and rho == r["rho"] == e["rho"]
        assert E == r["E"] and nHD > 0
        emit = nHD*hd_fit(10.,nH)/rho
        ratio = 1-group_balance(T,E,edge)
        bath_excess = -group_balance(bath,E,edge)
        predicted = emit*(ratio-1)
        measured = math.fsum([r["lines"],-r["H"],-r["He"],-r["Heplus"]])
        assert predicted > 0 and measured > 0
        # Compare on the same single-precision scale as the saved line
        # diagnostic. Retain the actual discrepancy in double precision.
        assert abs(predicted/measured-1) < 2**-23
        limit = upper*nHD/rho
        assert 0 < -lte(lines,T,bath)[1] <= math.nextafter(upper, math.inf)
        yield dict(step=step,zone=zone,T_K=T,nH=nH,nHD=nHD,emit=emit,ratio=ratio,
                   HD=measured,relative_error=abs(predicted/measured-1),
                   bath_excess=bath_excess,bath_limit=limit,HD_over_limit=measured/limit,
                   H2=e["line"],convection=e["conv"],total=e["total"])
    pinned_provenance(run,pin,steps)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    rows = list(audit(*map(Path,sys.argv[1:5]),*map(int,sys.argv[5:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
