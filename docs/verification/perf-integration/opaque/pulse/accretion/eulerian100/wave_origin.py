"""Inward acoustic reach of central sign changes on fixed Eulerian grids."""
from bisect import bisect_right
import csv
import math
from pathlib import Path
import sys

from cloud_acoustics import sound_speed
from force_window import saved_frames
from gravity import G
from nested_clock import history, elapsed
from profiles import checkpoint


def reach(r, times, speeds, end, weight=0.5):
    # Reverse dr/dt = u-c. Each interval uses one temporal interpolation
    # of the shell speeds. Cross every intervening shell explicitly.
    x = 0.
    for j in range(end, 0, -1):
        dt = times[j]-times[j-1]
        if not dt > 0:
            raise ValueError("non-increasing time")
        while dt > 0:
            i = bisect_right(r, x)-1
            if i >= len(r)-1:
                raise ValueError("ray left saved mesh")
            v = (1-weight)*speeds[j-1][i]+weight*speeds[j][i]
            if not 0 < v < math.inf:
                raise ValueError("inward sound path unresolved")
            crossing = (r[i+1]-x)/v
            if crossing > dt:
                x += v*dt
                break
            x = r[i+1]
            dt -= crossing
    return x


def events(root, nz, tff, stop):
    clocks = history(root)
    times, speeds, rates = [], [], []
    last = 0
    for j, _, f in saved_frames(root, 0, stop):
        _, (r, u, rho, T) = checkpoint(root, j, nz, ("r", "u", "rho", "T"))
        if j == 0:
            grid, initial = r, u
        if r != grid or r[0] != 0 or u[0] != 0 or len(r) != nz+1 or any(
                b <= a for a, b in zip(r, r[1:])):
            raise ValueError("expected fixed spherical mesh")
        s = dict(u=u, rho=rho, T=T)
        velocity = []
        for i in range(nz):
            c = sound_speed(f, s, i)
            velocity.append(c-(u[i]+u[i+1])/2 if c else math.nan)
        speeds.append(velocity)
        times.append(elapsed(clocks[j], clocks[0]))
        rates.append(u[1]*tff/r[1])
        if j and (rates[j] > 0) != (rates[j-1] > 0):
            lo, hi = (reach(r, times, speeds, k) for k in (j-1, j))
            i = bisect_right(r, hi)-1
            sensitivity = max(abs(reach(r, times, speeds, j, w)-hi) for w in (0., 1.))
            yield (nz, j, times[j-1]/tff, times[j]/tff, max(rates[last:j], key=abs),
                   lo, hi, sensitivity, i+1, initial[i], initial[i+1])
            last = j


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("--nz", type=int, choices=(219,233), default=233)
    parser.add_argument("--age", type=float, help="include first endpoint reaching this parent free-fall age")
    args = parser.parse_args()
    parent, trial = args.parent, args.trial
    _, (rho,) = checkpoint(parent, 0, 209, ("rho",))
    tff = math.sqrt(3*math.pi/(32*G*rho[0]))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("nz step start_tff end_tff prior_peak_rate start_reach_cm end_reach_cm time_sensitivity_cm end_shell initial_inner_cms initial_outer_cms".split())
    for root, nz in ((parent, 209), (trial, args.nz)):
        stop = 110
        if args.age is not None:
            from nested_clock import bracket
            _, stop, _ = bracket(history(root), (args.age*tff, 0.))
        writer.writerows(events(root, nz, tff, stop))
