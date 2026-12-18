"""Separate neutral, ion-mediated and association currents at fixed H, H⁺, H₂."""
from fractions import Fraction
from math import isfinite

from cloud_spectrum import check


def stationary(pool, p, q, u, v, e, f, a, b):
    """Solve the closed D, D⁺, HD subsystem with forward rates p,u,e,a.

    D → D⁺ → HD has two reversible edges. Neutral exchange and association
    both connect D and HD directly. All eight coefficients are in s⁻¹.
    """
    if min(pool, p, q, u, v, e, f, a, b) <= 0:
        raise ValueError("Expected positive reservoir densities and rates")
    # Eliminate D⁺, retaining its contribution to the conserved inventory.
    g, h = p*u/(q+u), q*v/(q+u)
    forward, reverse = e+g+a, f+h+b
    scale = pool / ((1+p/(q+u))*reverse + (1+v/(q+u))*forward)
    d, hd = scale*reverse, scale*forward
    dp = (p*d+v*hd)/(q+u)
    # Pair currents point forward on the first route and back on the second.
    ni = scale*(e*h-f*g)
    na = scale*(e*b-f*a)
    ia = scale*(g*b-h*a)
    assert d+dp+hd == pool
    assert p*d-q*dp == u*dp-v*hd == ia-ni
    assert e*d-f*hd == na+ni and a*d-b*hd == -na-ia
    return dict(d=d, dp=dp, hd=hd, neutral_ion=ni, neutral_assoc=na, ion_assoc=ia)


def diagnose(row, ion, hp, dp):
    """Return volume rates separately from dimensionless indicators for one cell."""
    check(all(map(isfinite,ion.values())) and
          all(ion[k]==row[k] for k in ("shell","step","T")), "Ion sample mismatch")
    check(ion["nHp"]==hp*row["nH_tot"] and ion["nDp"]==dp*row["nD_tot"],
          "Ion densities disagree with checkpoint")
    direct = ion["k52"]*ion["nDp"]*row["nH2"] - ion["k53"]*row["nHD"]*ion["nHp"]
    check(direct==row["ionic"], "Ionic HD source mismatch")

    # Exact rational arithmetic on the binary64 inputs keeps even a zero
    # current testable without a tolerance. It cannot undo input rounding.
    H, X, D, HD, e, f, a, b, B = (Fraction(row[k]) for k in
        ("nH","nH2","nD","nHD","e","f","a","b","required"))
    P, I, k50, k51, k52, k53 = (Fraction(ion[k]) for k in
        ("nHp","nDp","k50","k51","k52","k53"))
    p, q, u, v = k50*P, k51*H, k52*X, k53*P
    pool = D+I+HD
    native = stationary(pool,p,q,u,v,e,f,a,b)
    # Hold the forward fits and charge exchange fixed. Both exchange routes
    # would require HD/D = B X/H if the H₂ association pair were balanced.
    target = B*X/H
    neutral = stationary(pool,p,q,u,v,e,e/target,a,b)
    both = stationary(pool,p,q,u,p*u/(q*target),e,e/target,a,b)
    assert both["neutral_ion"]==0
    currents = dict(cx=p*D-q*I, dp_net=ion["dp_net"], ionic=direct, h2_net=row["h2_net"],
                    hd_net=row["hd_net"],
                    neutral_ion=native["neutral_ion"], neutral_assoc=native["neutral_assoc"],
                    ion_assoc=native["ion_assoc"], neutral_only_loop=neutral["neutral_ion"],
                    both_exchange=both["neutral_assoc"]+both["ion_assoc"])
    indicators = dict(ion_over_required=p*u/(q*v*target),
                      neutral_over_ion=e*q*v/(f*p*u),
                      both_hd_change=(both["hd"]-native["hd"])/pool,
                      both_dp_ratio=both["dp"]/native["dp"],
                      h2_over_balance=target*b/a)
    for key in ("dp","hd","h2"):
        center = currents[key+"_net"]
        low, high = ion[key+"_lo"], ion[key+"_hi"]
        currents[key+"_shift"] = max(abs(low-center),abs(high-center))
        indicators[key+"_straddles"] = min(low,center,high)<0<max(low,center,high)
    return ({k:float(x) for k,x in currents.items()},
            {k:float(x) for k,x in indicators.items()})
