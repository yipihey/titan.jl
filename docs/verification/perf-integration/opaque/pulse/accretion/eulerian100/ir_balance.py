"""Compare the IR terms in accepted snapshots with the saved Explorer field."""
import csv
import math
import sys
from pathlib import Path

from force_window import saved_frames
from shell_summary import integrate, load, rows


def verify(r, ir, log_energy):
    if ir["continuum"] + ir["line"] != r["ir"]:
        raise ValueError("IR split mismatch")
    # Allow Float32 rounding of the archived logarithm at the observed scale.
    if not math.isclose(math.log10(ir["E"]), log_energy, abs_tol=2**-24):
        raise ValueError("IR energy mismatch")
    absorb = 2.99792458e10 * ir["kap_E"] * ir["E"]
    # The solver includes low words and compensated products.
    scale = abs(absorb) + abs(ir["emiss"])
    if abs(absorb-ir["emiss"]-ir["continuum"]) > 8*sys.float_info.epsilon*scale:
        raise ValueError("continuum mismatch")
    return absorb


def cold_hd(r, ir, frame, i):
    # Both Titan HD fits use their 10 K endpoint here. For the MG6
    # first edge (0.7551 eV) the Planck fraction rounds to one.
    if not 0 < r["T"] <= 10:
        raise ValueError("outside cold HD diagnostic")
    x, d = (10**frame[name][i] for name in ("logXH", "logXD"))
    doh = d/(2*x)
    nh = r["rho"]*(x+d)/1.6735575e-24
    hd = doh*frame["xHD"][i]
    neutral = nh*max(0., 1-frame["xHp"][i]-r["xH2"]-hd)
    lte = 10**(-55.5725+56.649-37.9102+12.698-2.02424+0.122393)
    low = neutral*10**(-23.175780-2*(1.5035261-2*(0.40871403-2*(0.17849311-2*(-0.077291388-2*0.10031326)))))
    j = nh*hd*lte*low/(lte+low)
    return j*(ir["E"]/(7.565733250033928e-15*r["T"]**4)-1)/r["rho"]


def report(root, archive, k, start, end):
    rates, changes, infrared = [load(root/(name+".csv")) for name in ("rates","changes","lines")]
    solver = {int(r["step"]): float(r["dt_s"]) for r in rows(archive/"solver.csv")}
    integrate(rates, changes, solver, k, start, end)
    frames = {s: f for s, _, f in saved_frames(archive,start,end)}
    for step in range(start, end+1):
        r, ir = rates[k, step], infrared[k, step]
        absorb = verify(r, ir, frames[step]["logE_1"][k-1])
        yield dict(step=step, k=k, T=r["T"], E=ir["E"], kap_E=ir["kap_E"],
                   absorption=absorb, emiss=ir["emiss"], line=ir["line"], hd_est=cold_hd(r, ir, frames[step], k-1),
                   ir=r["ir"], h2=r["h2"], gravity=r["gravity"], advect=r["advect"],
                   total=r["total"])


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    for i, row in enumerate(report(Path(sys.argv[1]), Path(sys.argv[2]), *map(int, sys.argv[3:]))):
        if i == 0:
            writer.writerow(row)
        writer.writerow([f"{x:.10g}" for x in row.values()])
