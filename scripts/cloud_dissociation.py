"""Dilute ideal-gas sensitivity of the neutral H₂ rate to the bound levels.

python3 -B scripts/cloud_dissociation.py TABLE_ROOT DUNHAM.csv CHEMISTRY.csv
Use one location from cloud_chemistry.py. Both predictions keep the same
forward rate, neglect nonideal corrections and take ground-state H atoms.
"""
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
D0 = 4.478007 * 1.602176634e-12  # Titan.Constants, erg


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


def predict(sample, eos, full):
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
    return dict(step=sample["step"],zone=sample["zone"],T_K=T,Z_eos=a,Z_full=b,
                forward=gross,reverse_eos=rev_a,reverse_full=rev_b,
                net_eos=gross-rev_a,net_full=gross-rev_b,recorded=observed,
                eos_error_over_gross=(gross-rev_a-observed)/(gross+rev_a),
                reverse_ratio=b/a)


if __name__ == "__main__":
    root, source, history = map(Path,sys.argv[1:])
    full = read_states(root)
    with source.open() as f:
        eos = [(float(r["energy_erg"]),float(r["g"])) for r in csv.DictReader(f)]
    if len(eos)!=258 or eos[0]!=(0.,1.) or not all(0<=e<math.inf and 0<g<math.inf for e,g in eos):
        raise ValueError("Expected Titan's 258 Dunham levels")
    with history.open() as f:
        rows = [predict(row,eos,full) for row in csv.DictReader(f)]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
