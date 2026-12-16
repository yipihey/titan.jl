"""Cross-check the archived H2 chemistry and luminosity at streaming endpoints."""
import gzip
import json
import math
from pathlib import Path
import struct
import sys

import explorer_profiles as profiles
from check_stream_lw_stage import native, rows, save
from cloud_chemistry import binding, integrated, measure, shell_volume


def lw_step(rates, dt):
    """Fractional effect at frozen endpoint rates, with native H₂ densities."""
    values = []
    for row in rates:
        molecules = row["nH_tot"] * row["xH2"] / 2
        if molecules > 0:
            value = abs(row["lw"]) * dt / molecules
            assert math.isfinite(value)
            values.append((row["zone"], value))
    zone, peak = max(values, key=lambda x: x[1], default=(None, None))
    return dict(step=rates[0]["step"], lw_peak_step=peak, lw_peak_shell=zone if peak else None,
                lw_step_zones=len(values), centre_lw_fraction_per_step=dict(values).get(1))


def check(archive, series, out, *, include_lw=False):
    view = archive/"view"
    _, stride = profiles.inspect_snapshot(view)
    raw = profiles.frame_delta(profiles.interleave(gzip.decompress((view/profiles.BINARY).read_bytes())),
                               stride, decode=True)
    index = json.loads((view/"frames.json").read_bytes())
    manifest = rows(archive/"lw/index.csv")
    versions = rows(archive/"checked.csv")
    first = None
    centres, totals, powers, exposures = [], [], [], []
    for line, record in zip(rows(archive/"energy/line_work.csv"), rows(archive/"leg/steps.csv"), strict=True):
        k = int(line["step"])
        assert k == int(record["step"]) and k > 0
        assert not centres or k == centres[-1]["step"] + 1
        digest = (series/f"checkpoint-{k}/sha256").read_text().strip()
        proof = manifest[k-1]
        assert k == int(proof["step"]) == int(versions[k-1]["step"])
        assert digest == proof["digest"] and versions[k-1]["angular"] == line["angular"]
        cfg, clock, state = native(series,k)
        if first is None:
            first = cfg, state["r"]
        assert (cfg, state["r"]) == first
        frame = index["frames"][k]
        n = frame["n"]
        assert n == len(state["T"]) == int(proof["nz"])
        data = {name: struct.unpack_from(f"<{n}f",raw,frame["off"]+4*n*j)
                for j,(name,_) in enumerate(index["fields"])}
        s = dict(zip(index["scalars"], frame["s"], strict=True))
        assert s["step"] == k and clock == (s["time_s"],s["time_lo_s"])
        for item in (line,record,proof):
            assert clock == (float(item["time"]),float(item["time_lo"]))
        assert s["dt_s"] == float(record["dt"]) == float(line["dt"]) > 0
        step = dict(step=k,t_s=clock[0],dt_s=s["dt_s"])
        rates = [measure(data,step,state,j) for j in range(n)]
        if include_lw:
            exposures.append(lw_step(rates,s["dt_s"]))
        radii = state["r"]
        centres.append(rates[0])
        totals.append(integrated(rates,radii))
        power = binding(rates,radii,data["h2_line_net"])
        # Telescoping luminosity differences must recover the endpoint
        # transfer, independently of line cooling and the step quadrature.
        volumes = [shell_volume(a,b) for a,b in zip(radii[:-1],radii[1:],strict=True)]
        terms = [v*q for v,q in zip(volumes,data["h2_div"],strict=True)]
        escape = float(line["bdf_escape"])
        gap = math.fsum([*terms,-escape])
        # One Float32 spacing per term covers rounding to the nearest
        # float and leaves the other half for Float64 volume and power
        # arithmetic. Scale by gross power so opposing shells cannot
        # hide errors. 2^-149 is the subnormal spacing in power density.
        assert math.isfinite(escape) and all(map(math.isfinite,terms))
        scale = math.fsum(map(abs,terms))
        limit = 2**-23*scale + 2**-149*math.fsum(volumes)
        assert abs(gap) <= limit
        powers.append(dict(**power,bdf_escape=escape,divergence_gap=gap,rounding_limit=limit))
    assert centres
    out.mkdir()
    for name, table in (("centre",centres),("integrated",totals),("power",powers)):
        save(out/(name+".csv"),table)
    if include_lw:
        save(out/"lw-step.csv",exposures)


if __name__ == "__main__":
    include_lw = sys.argv[1:2] == ["--lw-step"]
    args = sys.argv[2:] if include_lw else sys.argv[1:]
    if not __debug__ or len(args)!=3:
        raise SystemExit("Enable assertions and supply [--lw-step] ARCHIVE NATIVE_SERIES OUTPUT")
    check(*map(Path,args),include_lw=include_lw)
