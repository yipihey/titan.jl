"""Extract the dashed third output of ABN02 Figure 2 from the pinned PDF.

python3 -B scripts/abn02_third.py ABN02.pdf > third.csv

The red paths in the same panels must reproduce the archived input.
The third output is an independent comparison and never used to set gas fields.
"""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
PDF = "8a117ab3d318454d41c06536ad719f6803fda2282086ced16597430f8764cc7a"
# Drawing order on the vector page, verified independently on the red paths.
ORDER = ("n_r","fH2_M","fHI_M","vr_M","T_M","M_r")
XR = "x: radius [pc] (A bottom)"
XB = "x: radius [pc] (B bottom-edge ticks, labels of A)"
XM = "x: M_enc [Msun] (E bottom, shared C/D/E)"
YC = "y: mass fractions (C right)"
AXES = {"n_r": (XR,"y: n [cm^-3] (A left)"), "M_r": (XB,"y: M_enc [Msun] (B left)"),
        "fH2_M":(XM,YC), "fHI_M":(XM,YC), "T_M":(XM,"y: T [K] (D right)"),
        "vr_M":(XM,"y: v [km/s] (E right, linear)")}


def vertices(path):
    matrix = path.get("transform","")
    if not matrix.startswith("matrix(") or not matrix.endswith(")"):
        raise ValueError("Expected a local Cairo transformation")
    a,b,c,d,x0,y0 = map(float,matrix[7:-1].split(","))
    words = path.attrib["d"].split()
    if len(words)%3 or words[::3]!=["M"]+["L"]*(len(words)//3-1):
        raise ValueError("Expected one connected polygonal path")
    for x,y in zip(map(float,words[1::3]),map(float,words[2::3]),strict=True):
        yield a*x+c*y+x0,b*x+d*y+y0


def extract(svg):
    axes = json.loads((ROOT/"archive/lib/popiii/abn02fin/calib.json").read_text())
    def value(key,p):
        axis = axes[key]
        return axis["slope_per_pt"]*p+axis["offset"]
    red,third = [],[]
    for path in ET.parse(svg).iter("{http://www.w3.org/2000/svg}path"):
        dash = path.get("stroke-dasharray","").replace(","," ").split()
        if dash==["6.65974","13.3195"] and path.get("stroke","").replace(" ","")=="rgb(100%,0%,0%)":
            red.append(path)
        elif dash==["33.2987","33.2987"]:
            third.append(path)
    def calibrated(paths):
        for name,path in zip(ORDER,paths,strict=True):
            x,y = AXES[name]
            for px,py in vertices(path):
                yield name,f"{value(x,px):.5f}",f"{value(y,py):.5f}",f"{px:.4f}",f"{py:.4f}"
    with (ROOT/"data/abn02_red_fig2.csv").open() as stream:
        rows = csv.reader(line for line in stream if not line.startswith("#"))
        header = next(rows)
        expected = sorted(tuple(row) for row in rows if row[0] in ORDER)
    if sorted(calibrated(red))!=expected:
        raise ValueError("Red reference vertices or calibration differ")
    return header,list(calibrated(third))


def main(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=PDF:
        raise ValueError("Wrong ABN02 PDF revision")
    with tempfile.TemporaryDirectory() as tmp:
        svg = Path(tmp)/"figure.svg"
        subprocess.run(["pdftocairo","-svg","-f","4","-l","4",pdf,svg],check=True)
        header,rows = extract(svg)
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)


if __name__=="__main__":
    main(Path(sys.argv[1]))
