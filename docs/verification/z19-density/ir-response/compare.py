"""Render the positive IR response examples with python3 compare.py > compare.svg."""
import csv
from math import log10
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = [
    ("red", 39, 119, "Red startup"),
    ("fine", 34, 139, "Cloud before pulse"),
    ("fine", 93, 139, "Hot neighbor"),
    ("short", 115, 113, "Shorter replay"),
    ("dense", 180, 1, "Core at 1374 K"),
    ("dense", 220, 1, "Core at 2945 K"),
    ("dense", 230, 1, "Core at 4211 K"),
]
INK, BLUE, GOLD = "#203042", "#0067a2", "#a7480c"


def label(x,y,txt,size=16,color=INK,anchor="start"):
    print(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{txt}</text>')


def scale(exponent):
    return 236+28*(exponent+12)


print('<svg xmlns="http://www.w3.org/2000/svg" width="840" height="492" font-family="sans-serif">')
print('<rect width="100%" height="100%" fill="#fbfcfe"/>')
label(22,34,"Infrared response to a local temperature change",24)
label(22,62,"Ratio to the gas enthalpy response at fixed density and composition")
label(22,98,"Step / shell",16)
label(236,98,"● Transport",17,BLUE)
label(398,98,"◇ Equilibrium",17,GOLD)
for exponent in range(-12,9,2):
    x = scale(exponent)
    color = "#768699" if exponent==0 else "#d8e0e8"
    print(f'<path d="M{x},113 V445" stroke="{color}"/>')
    label(x,471,"1" if exponent==0 else f"1e{exponent}",15,anchor="middle")
for i,(group,step,zone,title) in enumerate(CASES):
    with (HERE/group/"analysis.csv").open() as stream:
        row, = (r for r in csv.DictReader(stream) if (int(r["step"]),int(r["zone"]))==(step,zone))
    y = 134+48*i
    label(22,y,title,17)
    label(22,y+18,f"{step} / {zone}",14,"#485c71")
    a,b = [scale(log10(float(row[k]))) for k in ("ratio","eq_ratio")]
    print(f'<path d="M{a},{y+3} H{b}" stroke="#abb9c9" stroke-width="3"/>')
    print(f'<circle cx="{a}" cy="{y+3}" r="5" fill="{BLUE}"/>')
    print(f'<path d="M{b},{y-6} l9,9 -9,9 -9,-9 Z" stroke="{GOLD}" fill="none" stroke-width="2"/>')
print("</svg>")
