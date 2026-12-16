"""Check stability diagnostics against explicit perturbations of the gas."""
from itertools import product
from pathlib import Path
import sys

from check_mixed_lw import rows
from scvh_core import numeric


def verify(file):
    data={}
    for r in rows(file):
        v=numeric(r,("dissolve",))
        key=(v["rs"],r["dissolve"],v["T"])
        assert key not in data
        assert min(v[q] for q in ("held_cv","held_rho","held_gamma","cv","P"))>0
        assert v["err"]<=1e-11
        for exact,fd in (("gamma","gamma_fd"),("held_gamma","held_fd"),("chi_rho","chi_rho_fd")):
            assert v[exact]*v[fd]>0
        data[key]=v
    assert set(data)==set(product((2.6,3.,4.),("true","false"),range(12500,22501,125)))
    return data


def svg(data):
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 780 488" role="img" aria-labelledby="title desc">'
    yield '<title id="title">Pressure response of pure hydrogen at 0.1534 g/cm³</title>'
    yield '<desc id="desc">At constant entropy, pressure falls with compression in a narrow region near 16,500 K. Fixing the molecular ion fraction removes the negative response.</desc>'
    yield '<rect width="780" height="488" fill="white"/>'
    yield '<g fill="#153047" font-family="sans-serif" font-size="16">'
    yield '<text x="28" y="34" font-size="22" font-weight="bold">Adiabatic pressure response Γ₁</text>'
    yield '<text x="28" y="62">Pure hydrogen at 0.1534 g/cm³ · samples every 125 K</text>'
    yield '<path d="M30 88h25" stroke="#116659" stroke-width="4"/><text x="62" y="93">With ion dissolution</text>'
    yield '<path d="M248 88h25" stroke="#98304c" stroke-width="4"/><text x="280" y="93">Without</text>'
    yield '<path d="M395 88h31" stroke="#244154" stroke-width="3" stroke-dasharray="7 4"/><text x="435" y="93">H₂⁺ held at its equilibrium abundance</text>'
    x=lambda t:72+(t-12500)*0.067
    y=lambda g:312-g*92
    yield '<rect x="72" y="312" width="670" height="92" fill="#fff2e4"/>'
    for value in range(-1,3):
        color="#466070" if value==0 else "#ced8df"
        yield f'<path d="M72 {y(value)}h670" stroke="{color}"/>'
        yield f'<text x="55" y="{y(value)+6}" text-anchor="end">{value}</text>'
    for t in range(12500,22501,2000):
        yield f'<text x="{x(t)}" y="430" text-anchor="middle">{t:,}</text>'
    yield '<text x="407" y="466" text-anchor="middle">Temperature (K)</text>'
    yield '<text x="491" y="365" fill="#784321">Negative sound speed squared</text>'
    for d,color in (("false","#98304c"),("true","#116659")):
        for field,dash in (("gamma","none"),("held_gamma","7 4")):
            values=[(t,data[2.6,d,t][field]) for t in range(12500,22501,125)]
            points=" ".join(f"{x(t):.2f},{y(v):.3f}" for t,v in values)
            yield f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="3" stroke-dasharray="{dash}"/>'
            t,v=min(values,key=lambda a:a[1])
            yield f'<circle cx="{x(t)}" cy="{y(v)}" r="4" fill="{color}"><title>{t} K · {field} = {v:.6f}</title></circle>'
    yield '</g></svg>'


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected ISOCHORES NEW_SVG")
    output=svg(verify(Path(sys.argv[1])))
    Path(sys.argv[2]).write_text("\n".join(output)+"\n")
