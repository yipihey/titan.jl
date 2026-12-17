"""Dilute ideal-gas sensitivity of the neutral H₂ rate to the bound levels.

python3 -B scripts/cloud_dissociation.py TABLE_ROOT DUNHAM.csv CHEMISTRY.csv
Use one location from cloud_chemistry.py. Keep the same forward rate and
neglect nonideal corrections. Compare both H₂ level lists at fixed ground-state
H, then isolate the effect of H excitation with the original H₂ levels.
Add --solver SOLVER.csv for the local response at each accepted duration.
Add --level-response to compare equilibrium molecular fractions at the
same neutral inventory and temperature with identical atomic populations.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import sys
import tomllib

from cloud_chemistry import M_H, forward

PLANCK = 6.62607015e-27
C = 2.99792458e10
KB = 1.380649e-16
EV = 1.602176634e-12  # erg
D0 = 4.478007 * EV  # Titan.Constants
# Same dilute neutral H level set as HI_DATA in src/eos/Helmholtz.jl.
H_LEVELS = [(13.59843449*EV*(1-1/n**2), 4*n**2) for n in range(1,51)]


def read_states(root):
    table = "H2lines/1H2__RACPPK.states"
    hashes = Path(__file__).resolve().parents[1]/"docs/verification/h2/tables.toml"
    data = (root/table).read_bytes()
    if hashlib.sha256(data).hexdigest() != tomllib.loads(hashes.read_text())[table]:
        raise ValueError("Mismatched H₂ level data")
    levels = []
    for line in data.splitlines():
        _, energy, g, J, _ = line.split()
        spin = 3 if int(J)%2 else 1
        if int(g) != spin*(2*int(J)+1):
            raise ValueError("Inconsistent nuclear spin weight")
        levels.append((float(energy)*PLANCK*C,int(g)))
    return levels


def partition(T, levels):
    if not 0 < T < math.inf:
        raise ValueError("Expected positive finite temperature")
    return math.fsum(g*math.exp(-e/(KB*T)) for e,g in levels)


def dissociation_constant(T, Z):
    # n(H)^2 / n(H₂) in cm^-3. Reduced mass is half an H atom.
    # The electronic and nuclear spins give four H ground states.
    return (math.pi*M_H*KB*T / PLANCK**2)**1.5 * 16/Z * math.exp(-D0/(KB*T))


def neutral_mode(T,H,H2,He,K):
    """Local derivative of d[H₂]/dt with respect to [H₂] in s⁻¹.

    Freeze T, He, other species and the total [H]+2[H₂]. K=[H]²/[H₂]
    at ideal chemical equilibrium. This is one channel of the rate
    Jacobian, with no thermal, transport or other species response.
    """
    if not (0<K<math.inf and H+2*H2>0 and all(0<=n<math.inf for n in (H,H2,He))):
        raise ValueError("Expected finite, nonnegative densities and a positive neutral inventory and K")
    k = forward(T,1.,0.,1.)
    c = k["forward_H"]*(H+H2/8)+k["forward_He"]*He
    # d[H]/d[H₂] = -2. The collider concentration changes too.
    slope = -15/8*k["forward_H"]*(H*H-K*H2) - c*(4*H+K)
    # Solve 2[H]² + K[H] - K([H]+2[H₂]) = 0 at the same inventory.
    total = H+2*H2
    atom_eq = 2*total/(1+math.sqrt(1+8*total/K))
    return slope,atom_eq**2/K


def predict(sample, eos, full, *, dt=None, level_response=False):
    T = float(sample["T_K"])
    # Recover the atomic density from the independent H-collider column,
    # which is k_H(T) n(H)^3. This retains the same deuterium convention.
    k = forward(T,1.,0.,0.)["forward_H"]
    H = math.cbrt(float(sample["forward_H"])/k)
    H2 = float(sample["nH_tot"])*float(sample["xH2"])/2
    if not (0 < H < math.inf and 0 <= H2 < math.inf):
        raise ValueError("Expected neutral gas")
    gross = math.fsum(float(sample["forward_"+a]) for a in ("H","H2","He"))
    observed = float(sample["neutral"])
    a, b = partition(T,eos), partition(T,full)
    rev_a = gross*dissociation_constant(T,a)*H2/(H*H)
    rev_b = gross*dissociation_constant(T,b)*H2/(H*H)
    # The two H atoms in the products contribute two factors of Z_H.
    # Keep the earlier ground-state predictions available as controls.
    Z_H = partition(T,H_LEVELS)
    rev_excited = rev_a*(Z_H/4)**2
    row = dict(step=sample["step"],zone=sample["zone"],T_K=T,Z_eos=a,Z_full=b,
                forward=gross,reverse_eos=rev_a,reverse_full=rev_b,
                net_eos=gross-rev_a,net_full=gross-rev_b,recorded=observed,
                eos_error_over_gross=(gross-rev_a-observed)/(gross+rev_a),
                reverse_ratio=b/a,Z_H=Z_H,reverse_excited_H=rev_excited,
                excited_error_over_gross=(gross-rev_excited-observed)/(gross+rev_excited))
    if dt is not None or level_response:
        He = float(sample["forward_He"])/forward(T,H,0.,1.)["forward_He"]
        K = dissociation_constant(T,a)*(Z_H/4)**2
        slope,eq = neutral_mode(T,H,H2,He,K)
    if dt is not None:
        if not 0<dt<math.inf:
            raise ValueError("Invalid step duration")
        row.update(dt_s=dt,xH2=float(sample["xH2"]),xH2_eq=2*eq/float(sample["nH_tot"]),
                   dR_dH2_s=slope,relaxation_s=-1/slope if slope<0 else None,
                   dt_over_relaxation=-dt*slope if slope<0 else None)
    if level_response:
        # Compare roots, since a relative error in the difference of two
        # nearly balanced rates diverges as the net approaches zero.
        alt_K = dissociation_constant(T,b)*(Z_H/4)**2
        _,alt = neutral_mode(T,H,H2,He,alt_K)
        scale = 2/float(sample["nH_tot"])
        row.update(xH2_eq=2*eq/float(sample["nH_tot"]),xH2_eq_full=scale*alt,
                   delta_xH2_eq=scale*(alt-eq),delta_reverse_fraction=alt_K/K-1)
    return row


def read_eos(source):
    with source.open() as f:
        eos = [(float(r["energy_erg"]),float(r["g"])) for r in csv.DictReader(f)]
    if len(eos)!=258 or eos[0]!=(0.,1.) or not all(0<=e<math.inf and 0<g<math.inf for e,g in eos):
        raise ValueError("Expected Titan's 258 Dunham levels")
    return eos


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root","source","history"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--solver",type=Path,help="Match solver.csv and include local neutral relaxation")
    parser.add_argument("--level-response",action="store_true",
                        help="Compare equilibrium roots at fixed T and neutral inventory")
    args = parser.parse_args()
    root,source,history = args.root,args.source,args.history
    full = read_states(root)
    eos = read_eos(source)
    steps = {}
    if args.solver:
        with args.solver.open() as f:
            for r in csv.DictReader(f):
                if r["step"] in steps:
                    raise ValueError("Duplicate solver step")
                steps[r["step"]] = r
    rows = []
    with history.open() as f:
        for row in csv.DictReader(f):
            dt = None
            if args.solver:
                stat = steps[row["step"]]
                if float(stat["time_s"])!=float(row["time_s"]):
                    raise ValueError("Mismatched solver clock")
                dt = float(stat["dt_s"])
            rows.append(predict(row,eos,full,dt=dt,level_response=args.level_response))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
