"""Check equal-time profiles at 1, 2 and 4 subdivisions of a Run 66 proposal.

Read the native states independently of the Julia angular and restart audit.
Compare successive differences. No Richardson extrapolation is assumed.
"""
import math
from pathlib import Path
import sys

from check_stream_lw_stage import native, rows, save
from compare_cloud_states import shell_volume


def profiles(audit, paths):
    centres = rows(audit/"centres.csv")
    checked = rows(audit/"checked.csv")
    bands = rows(audit/"band.csv")
    states = []
    for n,directory in zip((1,2,4), paths, strict=True):
        mode = f"split{n}"
        run, = (r for r in checked if r["mode"]==mode)
        line = [r for r in centres if r["mode"]==mode]
        assert len(line)==int(run["n"])==n
        last = line[-1]
        k = int(last["step"])
        config,clock,s = native(directory,k)
        if n==1:
            baseline = config,clock,s["r"],int(run["step"])
            duration = float(last["dt"])
        assert (config,clock,s["r"],k-n+1)==baseline
        assert clock==(float(last["time"]),float(last["time_lo"]))
        assert all(float(r["dt"])==duration/n for r in line)
        assert all(float(last[col])==s[field][0] for col,field in
                   (("T","T"),("rho","rho"),("xH2","x_chem_2"),("E","E_3")))
        band, = (r for r in bands if r["mode"]==mode and int(r["step"])==k)
        assert max(s["E_3"])==float(band["peak"]) and min(s["E_3"])>=0
        assert len(s["r"])==len(s["F_3"])==len(s["E_3"])+1 and s["r"][0]==0
        states.append(s)
    return states


def comparison(states):
    radii = states[0]["r"]
    volumes = [shell_volume(a,b) for a,b in zip(radii[:-1],radii[1:],strict=True)]
    records = []
    for field in ("T","rho","x_chem_2","E_3","F_3"):
        prev = None
        for n,(coarse,fine) in enumerate(zip(states[:-1],states[1:],strict=True)):
            a,b = coarse[field],fine[field]
            diff = [abs(x-y) for x,y in zip(a,b,strict=True)]
            k = max(range(len(diff)),key=diff.__getitem__)
            norm = max(map(abs,b))
            assert norm>0 and len(diff)==len(volumes)+(field=="F_3")
            delta = diff[k]
            volume_ratio = None
            if field=="E_3":
                def energy(x):
                    return math.fsum(v*y for v,y in zip(volumes,x,strict=True))
                volume_ratio = energy(diff)/energy(b)
            records.append(dict(field=field,coarse=2**n,fine=2**(n+1),
                                index=k+1,r_cm=radii[k if field=="F_3" else k+1],
                                coarse_value=a[k],fine_value=b[k],max_abs=delta,
                                over_fine_peak=delta/norm,volume_ratio=volume_ratio,
                                ratio_to_previous=delta/prev if prev else None))
            prev = delta
    return records


def audit_profiles(audit, paths, out):
    states = profiles(audit,paths)
    changes = comparison(states)
    pairs = [r for r in rows(audit/"matched.csv") if r["mode"] in ("split2","split4")]
    for result,n in zip(pairs,(2,4),strict=True):
        assert result["mode"]==f"split{n}" and result["reference"]==f"split{n//2}"
        for field,key in (("T","T_K"),("x_chem_2","hydrogen"),("E_3","LW_delta")):
            row, = (d for d in changes if d["fine"]==n and d["field"]==field)
            assert row["max_abs"]==float(result[key])
    save(out,changes)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Enable assertions and supply AUDIT FULL HALF QUARTER OUTPUT")
    audit_profiles(Path(sys.argv[1]),list(map(Path,sys.argv[2:5])),Path(sys.argv[5]))
