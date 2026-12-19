"""Recover blue solid or red dotted gas profiles and the blue solid halo in ABN02 Figure 2, using Titan v1's axis fits."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
PDF_SHA256 = "8a117ab3d318454d41c06536ad719f6803fda2282086ced16597430f8764cc7a"
CALIBRATION = ROOT / "archive/lib/popiii/abn02fin/calib.json"


def vertices(path):
    matrix = path.attrib["transform"]
    a,b,c,d,e,f = map(float, matrix.removeprefix("matrix(").removesuffix(")").split(","))
    parts = path.attrib["d"].split()
    if parts[0] != "M" or len(parts)%3 or set(parts[3::3]) != {"L"}:
        raise ValueError("Expected one connected polyline")
    for u,v in zip(map(float,parts[1::3]), map(float,parts[2::3])):
        yield a*u+c*v+e,b*u+d*v+f


def extract(pdf, *, red=False):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("Expected arXiv astro-ph/0112088v1, see pinned PDF hash")
    with tempfile.TemporaryDirectory() as directory:
        page = Path(directory)/"page.svg"
        subprocess.run(["pdftocairo","-f","4","-l","4","-svg",pdf,page],check=True)
        strokes = list(ET.parse(page).iter("{http://www.w3.org/2000/svg}path"))
        paths = [p for p in strokes
                 if p.get("stroke","").replace(" ","") == "rgb(0%,0%,100%)"
                 and "stroke-dasharray" not in p.attrib]
    fits = json.loads(CALIBRATION.read_text())

    def axis(prefix):
        fit, = [v for k,v in fits.items() if k.startswith(prefix)]
        return lambda x: fit["slope_per_pt"]*x + fit["offset"]

    # Document order A (gas, dark matter), C (molecular, atomic), E, D, B.
    gas,halo,h2,hi,velocity,temp,mass = paths
    if red:
        # The other red epoch is solid. Only the second output has dots
        # with circular markers. No corresponding red DM curve was drawn.
        gas,h2,hi,velocity,temp,mass = [
            p for p in strokes if p.get("stroke","").replace(" ","")=="rgb(100%,0%,0%)"
            and "stroke-dasharray" in p.attrib]
    radius = axis("x: radius [pc] (A")
    enclosed = axis("x: M_enc")
    fraction = axis("y: mass fractions")
    curves = [
        ("n_r",gas,radius,axis("y: n ")),
        ("M_r",mass,axis("x: radius [pc] (B"),axis("y: M_enc")),
        ("fH2_M",h2,enclosed,fraction),
        ("fHI_M",hi,enclosed,fraction),
        ("T_M",temp,enclosed,axis("y: T ")),
        ("vr_M",velocity,enclosed,axis("y: v ")),
        ("dm_z19_r",halo,radius,axis("y: n ")),
    ]
    epoch = "second output, red dotted gas and z19 halo" if red else "first output at z = 19, blue solid paths"
    print(f"# ABN02 Fig. 2, {epoch}. See scripts/abn02_z19.py.")
    print("# log10 axes in pc, solar masses, cm^-3, GeV cm^-3, mass fraction and K. vr in km/s is linear.")
    print("curve,x,y,page_x_pt,page_y_pt")
    for name,path,fx,fy in curves:
        for x,y in vertices(path):
            print(f"{name},{fx(x):.5f},{fy(y):.5f},{x:.4f},{y:.4f}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf",type=Path)
    parser.add_argument("--red",action="store_true")
    args = parser.parse_args()
    extract(args.pdf,red=args.red)
