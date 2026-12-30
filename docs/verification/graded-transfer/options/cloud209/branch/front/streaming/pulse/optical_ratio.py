"""Inspect where the archived optical pulse lies relative to the radial beam limit."""
import csv
from pathlib import Path
from math import pi
import sys

from retarded_pulse import inputs
from vacuum import C, LSUN


def ratios(parent):
    grid,_,samples = inputs(parent)
    for j,(a,b) in enumerate(zip(grid,grid[1:])):
        # F/(c E_shell) is an endpoint diagnostic. It is not the angular
        # factor computed inside either implicit time stage.
        states = [row[-1][j] for row in samples]
        h = [s["outer"]*LSUN/(4*pi*(b*C)**2*C*s["E"]) for s in states]
        q = a/b
        d = (1-q)*(2+q)/(1+q+q*q)
        if not all(0<x<=1 for x in h):
            raise ValueError("expected an outward optical stream")
        yield dict(zone=j+163,samples=len(h),radius_ratio=q,min_flux_ratio=min(h),
                   max_flux_ratio=max(h),min_factor=1/(1+d*max(h)),
                   max_factor=1/(1+d*min(h)),radial_factor=1/(1+d))


if __name__=="__main__":
    result = list(ratios(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
