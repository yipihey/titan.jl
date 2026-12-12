"""Read accepted H2 cloud frames. Usage: cloud_centre.py RUN FIRST LAST > centre.csv"""
import csv
import math
from pathlib import Path
import sys

from force_window import frames_for_steps

L_SUN = 3.828e33  # erg/s, src/Constants.jl
M_SUN = 1.98847e33  # g


def centre(f, step):
    rho = f["logrho"]
    k = rho.index(max(rho))  # first maximum at the precision of the frame
    if "cv_heat" in f:
        conv = f["cv_heat"][0]
    else:
        # Legacy frames average the two face luminosities. The inner
        # luminosity vanishes by spherical symmetry. This reconstruction
        # loses any signal below the Float32 luminosity range.
        mass = M_SUN * 10**f["logm_o"][0]
        conv = -2 * L_SUN * f["L_conv"][0] / mass
    loss = f["h2_line_net"]
    row = dict(step=int(step["step"]), time_s=step["t_s"], peak_zone=k+1,
               peak_r_solar=10**f["logr"][k], peak_m_solar=10**f["logm"][k],
               peak_rho=10**rho[k], peak_T_K=10**f["logT"][k],
               centre_rho=10**rho[0], centre_T_K=10**f["logT"][0],
               centre_Trad_K=10**f["logTrad"][0],
               centre_xH2=f["xH2"][0], peak_xH2=f["xH2"][k],
               centre_conv_erg_g_s=conv, centre_h2_loss_erg_g_s=loss[0]/10**rho[0],
               peak_h2_loss_erg_g_s=loss[k]/10**rho[k])
    if not all(math.isfinite(float(x)) for x in row.values()):
        raise ValueError("Incomplete H2 cloud frame")
    return row


if __name__ == "__main__":
    out = None
    for f, step in frames_for_steps(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])):
        row = centre(f, step)
        if out is None:
            out = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            out.writeheader()
        out.writerow(row)
