"""Sightline bounds for individual H₂ and HD lines on a spherical shell grid."""
import math


def envelope(radii,alpha):
    """Bound |tau| at any frequency and impact parameter in a spherical grid.

    Replace each absolute line-centre opacity by the largest from that
    radius outwards. The resulting nonincreasing profile has its largest
    column along the central diameter. Bulk velocity shifts only reduce
    the local opacity relative to its peak.
    """
    if len(radii)!=len(alpha)+1 or radii[0]!=0:
        raise ValueError("Expected shells from zero radius")
    peak = 0.
    terms = []
    for i in reversed(range(len(alpha))):
        if not radii[i]<radii[i+1] or not math.isfinite(alpha[i]):
            raise ValueError("Invalid shell")
        peak = max(peak,abs(alpha[i]))
        terms.append(peak*(radii[i+1]-radii[i]))
    return 2*math.fsum(terms)
