"""Run with CDMS catalog, FRIGUS wheel and pinned Run 57 cloud directory."""
import csv
import math
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from cloud_hd_opacity import (C_LIGHT, H, K, M_D, M_H, contraction_time,
                              envelope, group_balance, history, ladder, opacity)


def checks(cat,wheel,run):
    # For a two-state chain, total variation decays exactly as
    # exp(-(a+b)t). Uniform scaling of both rates rescales its clock.
    for a,b in ((1.,1.),(0.,3.),(1e-12,2e-9)):
        t = contraction_time([[0.,a],[b,0.]])
        assert math.exp(-(a+b)*t) <= 1/math.e
        assert contraction_time([[0.,2*a],[2*b,0.]]) == t/2
    for bad in ([[0,0],[0,0]],[[0,1,0],[1,0,0],[0,0,0]],[[0,1],[math.nan,0]]):
        try:
            contraction_time(bad)
        except ValueError:
            continue
        raise AssertionError("Accepted invalid or non-mixing generator")
    assert envelope([0,1,2,5],[2,2,2])==20
    assert envelope([0,1,2,5],[1,-3,2])==24
    # Independently integrate chords of a shell with a transparent core.
    radii,alpha = [0,2,3,5],[0,2,-1]
    for i in range(101):
        impact = 5*i/100
        lengths = [math.sqrt(max(0,r*r-impact*impact)) for r in radii]
        column = 2*sum(abs(x)*(b-a) for x,a,b in zip(alpha,lengths,lengths[1:]))
        assert column <= envelope(radii,alpha)

    # Integrate the thermal profile at the catalog temperature. Recover
    # the printed intensity in cm² Hz per molecule for every transition.
    T = 300
    lines = ladder(cat)
    p = [1/5.0418]+[g*math.exp(-E/T)/5.0418 for E,g,_,_ in lines]
    for j,(line,row) in enumerate(zip(lines,cat.read_text().splitlines(),strict=True),1):
        nu = K*line[2]/H
        width = nu*math.sqrt(2*K*T/(M_H+M_D))/C_LIGHT
        strength = opacity(line,j,p,T,1.)*width*math.sqrt(math.pi)
        assert abs(strength/(10**float(row[21:29])*1e-8)-1)<2e-14
    assert opacity(lines[0],1,[.25,.75],T,1.)==0
    assert opacity(lines[0],1,[0,1],T,1.)<0
    assert group_balance(200.,0.,.7551)==1

    # Compare to the independent, saved Run 57 Julia residual replay.
    ref = ROOT/"docs/verification/z19-density"
    with tempfile.TemporaryDirectory() as tmp:
        pin = Path(tmp)/"prefix.sha256"
        pin.write_bytes(b"".join((ref/k/"prefix.sha256").read_bytes()
                                 for k in ("startup","continuation","crossing","origin")))
        rows = list(history(run,pin,cat,wheel,70))
    with (ref/"hd/spectrum.csv").open() as f:
        reference = list(csv.DictReader(f))
    with (ref/"hd/levels.csv").open() as f:
        levels = list(csv.DictReader(f))
    errors = []
    for pred,actual,model in zip(rows[1:],reference,levels,strict=True):
        assert pred["step"]==int(actual["step"])==int(model["step"])
        errors.append(abs(pred["centre_fit_erg_g_s"]/float(actual["HD_erg_g_s"])-1))
        assert abs(pred["centre_HD_cm3"]/float(actual["nHD_cm3"])-1)<1e-14
        expected = float(model["net"])*pred["centre_HD_cm3"]/pred["centre_rho"]
        assert abs(pred["centre_thin_erg_g_s"]/expected-1)<1e-12
    # Independent polynomial and Planck evaluations in Float64.
    assert len(errors)==70 and max(errors)<1e-12
    print("Run 57 central HD net comparison",len(errors),"steps, max relative error",max(errors))


if __name__=="__main__":
    checks(*map(Path,sys.argv[1:]))
