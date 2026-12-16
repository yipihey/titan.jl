"""How long could the weak-field approximation apply? Saved endpoints only."""
import math
from pathlib import Path
import sys

from check_lw_dose import BASE, band, clock, clock_after, measure, mixed_contract, rows, save, snapshot
from check_lw_energy_screen import energy_weights
from check_lw_shielding import planck

EARLY = BASE/"transition/mixed/early292"


def window(series):
    old, contract = mixed_contract(200)
    limits = old.config["solver"]
    chem, gas = limits["h2_coupling_tol"], limits["newton_tol"]
    assert chem == gas == 1e-6  # common reference line for this archived case
    edges = old.config["radiation"]["edges_ev"]
    group, factor = band(edges)
    assert group == 3 and 0 < min(chem, gas) <= max(chem, gas) < 1
    inputs = zip(range(201,293), rows(series/"steps.csv"), rows(EARLY/"dose/steps.csv"),
                 rows(EARLY/"dose/screen.csv"), strict=True)
    for n, row, recorded, screen in inputs:
        dt = float(row["dt"])
        new = snapshot(series/f"checkpoint-{n}",contract)
        assert dt > 0 and int(row["step"]) == int(screen["step"]) == n
        assert clock_after((old.time, old.time_lo), dt) == clock(row) == (new.time, new.time_lo)
        assert old.config == new.config and old.state["r"] == new.state["r"]
        direct = measure(n,dt,old,new)
        assert all(v == float(recorded[k]) for k,v in direct.items())
        assert direct["held"] == float(screen["chemical"])
        assert (chem,gas) == (float(screen["chem_tol"]),float(screen["gas_tol"]))
        # Sensitivity to a common fractional error at either endpoint,
        # using the gas at that same endpoint and the full step duration.
        incident, absorption = [], []
        for snap in (old,new):
            s = snap.state
            for i,(E,T,x2) in enumerate(zip(s["E_3"],s["T"],s["x_chem_2"],strict=True)):
                dose = dt*factor*E
                incident.append((dose,i+1,T,E))
                if T <= 1e4:
                    _, weight = energy_weights(T,x2,factor)
                    absorption.append((dose*weight,i+1))
        peak, shell, temp, energy = max(incident)
        assert 0 < direct["peak"] <= peak < math.inf and len(incident) == 200
        assert 0 <= len(incident)-len(absorption) <= 2*direct["hot"]
        # Absence of a valid estimate for any shell precludes a global cap.
        thermal = planck(temp,edges[1:3])
        band_loss = band_shell = cap = ""
        if not direct["hot"]:
            band_loss, band_shell = max(absorption)
            assert 0 < band_loss < math.inf
            cap = min(chem/peak,gas/band_loss)
        yield dict(step=n,dt=dt,hot=direct["hot"],exposure=peak,shell=shell,T=temp,
                   over_planck=energy/thermal if thermal > 0 else "",
                   shielded=direct["peak"],band_loss=band_loss,band_shell=band_shell,
                   fractional_scale=cap,above_exposure=int(peak > chem),
                   held_exchange=float(screen["thermal"]),above_exchange=int(float(screen["thermal"]) > gas))
        old = new


def figure(data):
    """Show the common dimensionless comparison scale through the last valid step."""
    valid = [r for r in data if r["step"] >= 235 and not r["hot"]]
    assert [r["step"] for r in valid] == list(range(235,262))
    curves = [("exposure","Unshielded H₂ exposure","#bd531c",80),
              ("shielded","Shielded H₂ exposure","#00746e",332),
              ("held_exchange","Energy response to lag","#5845ad",572)]
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 846 496" role="img">'
    yield '<title>LW exposure and sensitivity to lagging the radiation in the cloud</title>'
    yield '<rect width="846" height="496" fill="white"/>'
    yield '<g font-family="Helvetica, sans-serif" font-size="15" fill="#253449">'
    yield '<text x="26" y="35" font-size="23" font-weight="bold">When does the weak-field assumption fail?</text>'
    yield '<text x="26" y="61">Largest dimensionless responses over 100 shells · experimental collapse</text>'
    def x(step):
        return 80+28*(step-235)
    def y(exponent):
        return 111+12*(7-exponent)
    for n in range(-18,7,4):
        yield f'<text x="65" y="{y(n)+5}" text-anchor="end">1e{n}</text>'
        line = 'stroke="#55647a" stroke-dasharray="5 4"' if n == -6 else 'stroke="#dfe6ee"'
        yield f'<path d="M80 {y(n)}h728" {line}/>'
    for step in (235,239,243,247,251,255,257,261):
        yield f'<text x="{x(step)}" y="436" text-anchor="middle">{step}</text>'
    yield '<text x="444" y="459" text-anchor="middle">Accepted step</text>'
    yield '<text x="26" y="485" font-size="14">The dashed line marks 10⁻⁶. The curves measure different effects and use separate shell maxima.</text>'
    for key,name,color,left in curves:
        yield f'<path d="M{left} 88h21" stroke="{color}" stroke-width="3"/>'
        yield f'<text x="{left+27}" y="93" fill="{color}">{name}</text>'
        points = [(x(r["step"]),y(math.log10(r[key]))) for r in valid]
        coords = " ".join(f"{a},{b:.2f}" for a,b in points)
        yield f'<polyline fill="none" stroke="{color}" stroke-width="2.6" points="{coords}"/>'
        for (a,b),r in zip(points,valid,strict=True):
            radius = 5 if (key,r["step"]) in (("exposure",243),("held_exchange",257)) else 2.5
            label = f'{name} at {r["step"]} = {r[key]:.4g}'
            yield f'<circle cx="{a}" cy="{b:.2f}" r="{radius}" fill="{color}"><title>{label}</title></circle>'
    yield '</g></svg>'


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Expected SERIES OUTPUT_CSV")
    out = Path(sys.argv[2])
    if out.suffix != ".csv" or out.exists() or out.with_suffix(".svg").exists():
        raise SystemExit("Choose a fresh .csv path with space for its companion .svg")
    data = list(window(Path(sys.argv[1])))
    assert len(data) == 92
    save(out, data)
    out.with_suffix(".svg").write_text("\n".join(figure(data))+"\n")
