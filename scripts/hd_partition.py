"""Dilute, thermal neutral isotope exchange benchmark for a saved HD audit.

Read the original supplementary archive from Zúñiga et al. (2021),
https://doi.org/10.1021/acs.jpca.1c06468.s002. No table is installed
in the solver. Keep the same binding energies for every comparison.
"""
import csv
import hashlib
import math
from pathlib import Path
import sys
import zipfile


ARCHIVE = "567c054058f789ad039c6d5b15d793ead421f85b8e31a06457cd2a1c108f75c1"
M_H, M_D = 1.6735575e-24, 3.3444944e-24
DELTA_K = (4.51383 - 4.478007) * 1.602176634e-12 / 1.380649e-16


def partitions(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("Expected jp1c06468_si_002.zip from the published supplement")
    tables = {}
    with zipfile.ZipFile(path) as data:
        for isotope in ("h2", "hd"):
            with data.open(isotope + "_qint.txt") as f:
                if next(f).split()[:2] != [b"T(K)", b"Q_equi"]:
                    raise ValueError("Need equilibrium partition functions")
                table = [None]
                for t, q, *_ in map(bytes.split, f):
                    if float(t) != len(table) or not float(q) > 0:
                        raise ValueError("Invalid temperature grid or partition function")
                    table.append(float(q))
                tables[isotope] = table
    return tables


def evaluate(table, temperature):
    if not 1 <= temperature <= len(table) - 1:
        raise ValueError("Outside published partition grid")
    i = math.floor(temperature)
    return table[i] + (temperature - i) * (table[math.ceil(temperature)] - table[i])


def ratios(tables, temperature):
    h2, hd = (evaluate(tables[key], temperature) for key in ("h2", "hd"))
    binding = math.exp(DELTA_K / temperature)
    eos = binding * ((M_H + M_D) / (2 * M_D))**1.5
    # The tabulation includes all molecular spin weights. The neutral
    # atomic electronic weights cancel. The nuclear weights give 2/3.
    return binding, eos, eos * (2 / 3) * hd / h2


def benchmark(archive, source, out):
    tables = partitions(archive)
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("step", "T_K", "three_body", "helmholtz", "thermal", "exchange",
                     "three_over_thermal", "exchange_over_thermal"))
    for row in csv.DictReader(source):
        t, fit = float(row["T"]), float(row["fitted"])
        binding, eos, thermal = ratios(tables, t)
        if not math.isclose(binding, float(row["required"]), rel_tol=1e-12):
            raise ValueError("Unexpected dissociation convention")
        writer.writerow((row["step"], t, binding, eos, thermal, fit,
                         binding / thermal, fit / thermal))


if __name__ == "__main__":
    with open(sys.argv[2]) as source:
        benchmark(Path(sys.argv[1]), source, sys.stdout)
