"""Check local three-body H2 production against the published forward rates.

python3 -B scripts/cloud_chemistry.py RUN FIRST LAST [--zone 1] > history.csv
Requires h5dump. The selected shell is one-based. Use --zone peak for the
first density maximum at the resolution of the saved explorer profile.
Use --zone integrated to sum the signed chemical rates over spherical
volumes, separating net formation and destruction in different shells.
Use --zone binding to compare the neutral three-body binding power already
in the EOS with resolved line cooling at each saved endpoint.
"""
import argparse
import csv
import math
from pathlib import Path
import struct
import sys
import tomllib

from compare_cloud_states import checkpoint_frames, shell_volume

M_H = 1.6735575e-24  # g, Titan.Constants
M_HE = 6.646477e-24
D0_H2 = 4.478007 * 1.602176634e-12  # erg per molecule, Titan.Constants
CHANNELS = ("hm", "ion", "neutral", "electron", "lw", "hd")


def rate(frame, channel, k):
    mantissa = frame["frac_h2_rate_"+channel][k]
    exponent = frame["exp2_h2_rate_"+channel][k]
    # Rounding the binary fraction to Float32 can give exactly one.
    if not (exponent.is_integer() and (0.5 <= abs(mantissa) <= 1 or
                                      mantissa == 0 and exponent == 0)):
        raise ValueError("Invalid encoded H2 rate")
    value = math.ldexp(mantissa, int(exponent))
    if not math.isfinite(value) or value == 0 and mantissa != 0:
        raise ValueError("H2 rate out of range")
    return value


def forward(T, H, H2, He):
    """Molecules cm^-3 s^-1, rates from PSS83 Table 1 and GA08 §2.1.5, Table A1."""
    if not (0 < T < math.inf and all(0 <= n < math.inf for n in (H, H2, He))):
        raise ValueError("Invalid forward-rate inputs")
    pss = 5.5e-29 / T
    # GA08 Eq. 21 is a sensitivity comparison at the *same state*.
    abn = 1.14e-31 * T**-0.38 if T <= 300 else 3.9e-30 / T
    he = 6.9e-32 * T**-0.4 * H**2 * He
    return dict(forward_H=pss * H**3, forward_H2=pss / 8 * H**2 * H2,
                forward_He=he, abn_forward=abn * H**2 * (H + H2 / 8) + he)


def measure(frame, step, state, k):
    rho, T = state["rho"][k], state["T"][k]
    hp, h2, hep, hepp, _, hd = (state[f"x_chem_{j}"][k] for j in range(1, 7))
    p, d, he3, he4 = (state[f"Y_nuc_{j}"][k] for j in range(1, 5))
    for name, v in (("logrho", math.log10(rho)), ("logT", math.log10(T)),
                    ("xHp", hp), ("xH2", h2), ("xHep", hep), ("xHepp", hepp), ("xHD", hd)):
        if struct.pack("<f", v) != struct.pack("<f", frame[name][k]):
            raise ValueError(f"Checkpoint and profile differ in {name}")
    # Same elemental mass convention as _chem_comp_from_nuc, but use
    # the direct D/H ratio in this neutral, primordial gas reference.
    if p <= 0 or min(d, he3, he4, hp, h2, hep, hepp, hd) < 0:
        raise ValueError("Expected primordial gas with nonnegative abundances")
    n = rho * (p + 2*d) / M_H
    H = n * (1 - hp - h2 - d/p * hd)
    H2 = n * h2 / 2
    He = rho * (3*he3 + 4*he4) / M_HE * (1 - hep - hepp)
    ref = forward(T, H, H2, He)
    total = ref["forward_H"] + ref["forward_H2"] + ref["forward_He"]
    rates = {key: rate(frame, key, k) for key in CHANNELS}
    net = rate(frame, "net", k)
    scale = math.fsum(map(abs, rates.values()))
    gap = abs(math.fsum(rates.values()) - net)
    if scale == 0 and gap:
        raise ValueError("Nonzero net without sources")
    return dict(step=int(step["step"]), time_s=step["t_s"], zone=k+1,
                rho=rho, T_K=T, nH_tot=n, xH2=h2, **rates, net=net,
                channel_error=gap/scale if scale else 0, **ref,
                neutral_over_forward=rates["neutral"]/total if total else None,
                dt_over_chem=float(step["dt_s"])*abs(net)/H2 if H2 else None)


def integrated(rows, radii):
    """Instantaneous rates in molecules/s. There is no transport in these terms."""
    if not rows or len(radii) != len(rows)+1 or radii[0] != 0:
        raise ValueError("Expected all shells from the regular centre")
    volumes = [shell_volume(a,b) for a,b in zip(radii,radii[1:])]
    rates = [v*r["net"] for v,r in zip(volumes,rows)]
    species = [v*r["nH_tot"]*r["xH2"]/2 for v,r in zip(volumes,rows)]
    # The innermost connected region with net loss can be empty even
    # when more distant shells are dissociating molecules.
    count = next((i for i,s in enumerate(rates) if s >= 0),len(rows))
    defined = [r for r in rows if r["dt_over_chem"] is not None]
    worst = max(defined,key=lambda r:r["dt_over_chem"],default=None)
    channels = {k+"_s":math.fsum(v*r[k] for v,r in zip(volumes,rows)) for k in CHANNELS}
    return dict(step=rows[0]["step"],time_s=rows[0]["time_s"],
                molecules=math.fsum(species),net_s=math.fsum(rates),
                forming_s=math.fsum(s for s in rates if s>0),
                destroying_s=math.fsum(-s for s in rates if s<0),
                inner_loss_shells=count,inner_loss_radius_cm=radii[count],
                inner_loss_s=-math.fsum(rates[:count]) if count else 0.,
                inner_molecules=math.fsum(species[:count]),**channels,
                max_channel_error=max(r["channel_error"] for r in rows),
                defined_timescales=len(defined),
                fastest_zone=worst["zone"] if worst else None,
                max_dt_over_chem=worst["dt_over_chem"] if worst else None)


def binding(rows, radii, losses):
    """Ground-state energy release for 2H + M ⇌ H₂ + M, not an added source.

    Other channels can involve photons, ions or HD. Only a neutral
    collider that is unchanged cancels directly in the energy difference.
    Line losses are already net of continuum return. Preserve both signs.
    """
    if not rows or radii[0] != 0 or len(radii) != len(rows)+1 or len(losses) != len(rows):
        raise ValueError("Expected a complete spherical line profile")
    volume = [shell_volume(a,b) for a,b in zip(radii,radii[1:])]
    release = [r["neutral"] * D0_H2 for r in rows]
    if not all(map(math.isfinite, (*losses, *release))):
        raise ValueError("Nonfinite power density")
    power = math.fsum(v*q for v,q in zip(volume,release))
    cooling = math.fsum(v*q for v,q in zip(volume,losses))
    # Count only the connected central region where formation exceeds
    # positive cooling. Net radiative heating cannot satisfy this test.
    count = next((i for i,(q,lost) in enumerate(zip(release,losses))
                  if not q > lost > 0),len(rows))
    rho = rows[0]["rho"]
    return dict(step=rows[0]["step"],time_s=rows[0]["time_s"],
                centre_binding_erg_g_s=release[0]/rho,centre_line_loss_erg_g_s=losses[0]/rho,
                centre_ratio=release[0]/losses[0] if losses[0]>0 else None,
                binding_erg_s=power,line_loss_erg_s=cooling,
                ratio=power/cooling if cooling>0 else None,
                inner_shells=count,inner_radius_cm=radii[count])


def history(root, first, last, zone):
    config = tomllib.loads((root/"config.toml").read_text())
    cfg = config["microphysics"]
    if zone in ("integrated","binding") and config["mesh"]["geometry"] != "spherical":
        raise ValueError("Integrated rates require spherical volumes")
    if not (cfg["kinetics"] == "primordial_coupled" and cfg["include_nucnet"]
            and cfg["include_deuterium"]):
        raise ValueError("Expected the primordial, nuclear and deuterium networks")
    for frame, step, state in checkpoint_frames(root, first, last):
        profile = frame["logrho"]
        if len(profile) != len(state["rho"]):
            raise ValueError("Incompatible profile")
        if zone in ("integrated","binding"):
            rows = [measure(frame,step,state,k) for k in range(len(profile))]
            if zone == "binding":
                if "h2_line_net" not in frame:
                    raise ValueError("Binding comparison requires resolved H2 line transfer")
                yield binding(rows,state["r"],frame["h2_line_net"])
            else:
                yield integrated(rows,state["r"])
            continue
        k = profile.index(max(profile)) if zone == "peak" else int(zone)-1
        if not 0 <= k < len(profile):
            raise ValueError("Invalid zone")
        yield measure(frame, step, state, k)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("first", type=int)
    parser.add_argument("last", type=int)
    parser.add_argument("--zone", default="1")
    args = parser.parse_args()
    writer = None
    for sample in history(args.run, args.first, args.last, args.zone):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=sample, lineterminator="\n")
            writer.writeheader()
        writer.writerow(sample)
