"""Plot saved inner temperatures and the distribution of deuterium heat."""
from csv import DictReader
from math import ceil, floor, fsum
from pathlib import Path
import sys

from compare_cloud_states import read


def plot(folder):
    def table(name):
        with (folder/name).open() as stream:
            return [r for r in DictReader(stream) if r["mode"]=="joint_restored"]
    hist, radial = table("history.csv"), table("radial.csv")
    fixture = Path(__file__).resolve().parent/"fixtures/abn02/deuterium.h5"
    start = read(fixture,include_h2=False)[2]["T"][1]
    grids = (8,16,32)
    colors = ("#8c441c","#424eac","#00736d")
    series = [[(0.,start)]+[(float(r["elapsed_s"])/3600,float(r["T2"]))
                            for r in hist if int(r["n"])==n] for n in grids]
    states = [[r for r in radial if int(r["n"])==n] for n in grids]
    duration, = set(points[-1][0] for points in series)
    assert all([int(r["k"]) for r in state]==list(range(1,101)) for state in states)
    def text(x,y,label,size=14,anchor="start",color="#21364a",weight=400):
        print(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}">{label}</text>')
    def line(x1,y1,x2,y2):
        print(f'<path d="M{x1} {y1}L{x2} {y2}" stroke="#d4dce5"/>')

    print('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 1060" font-family="system-ui,sans-serif" role="img">')
    print('<title>Deuterium fixture, revised arithmetic. Shell 2 temperatures and the location of burning</title>')
    print('<rect width="860" height="1060" fill="white" rx="10"/>')
    text(24,34,"Where does timestep refinement change the temperature?",22,weight=650)
    text(24,60,"Historical burning test  ·  revised arithmetic  ·  each marker is a saved state",15)
    for i,(points,color) in enumerate(zip(series,colors)):
        text(90+236*i,91,f"{len(points)-1} accepted steps",16,color=color,weight=650)
    text(85,124,"Shell 2 temperature (million K)",16,weight=620)
    temps = [v/1e6 for points in series for _,v in points]
    low,high = floor(min(temps)*20)/20,ceil(max(temps)*20)/20
    def x(t):
        return 85+730*t/duration
    def y(temp):
        return 312-170*(temp-low)/(high-low)
    for k in range(5):
        v = low+k*(high-low)/4
        line(85,y(v),815,y(v))
        text(75,y(v)+4,f"{v:.3f}",anchor="end")
    for hour in range(0,ceil(duration),2):
        text(x(hour),331,hour,anchor="middle")
    text(450,354,"Elapsed time (hours)",anchor="middle")
    for i,(points,color) in enumerate(zip(series,colors)):
        pairs = [(x(t),y(v/1e6)) for t,v in points]
        path = " ".join(f"{a:.2f},{b:.2f}" for a,b in pairs)
        print(f'<polyline points="{path}" stroke="{color}" stroke-width="1.8" fill="none"/>')
        for a,b in pairs:
            print(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="{5-i}" fill="white" stroke="{color}" stroke-width="2"/>')
    delta = [abs(float(a["T"])-float(b["T"]))/1000 for a,b in zip(*states[1:],strict=True)]
    energy = [float(r["dp_erg"]) for r in states[-1]]
    heat = [100*v/fsum(energy) for v in energy]
    for bottom,values,label,color in ((515,delta,"Absolute endpoint temperature difference, 16 vs 32 steps (thousand K)","#424eac"),
                                       (692,heat,"Fraction of integrated d + p heat, 32 steps (%)","#00736d")):
        text(85,bottom-121,label,16,weight=620)
        limit = 10*ceil(max(values)/10)
        for tick in (0,limit//2,limit):
            v = bottom-100*tick/limit
            line(85,v,815,v)
            text(75,v+5,tick,anchor="end")
        for k,value in enumerate(values):
            assert value>=0
            h = 100*value/limit
            print(f'<rect x="{86+7.3*k:.2f}" y="{bottom-h:.3f}" width="5.3" height="{h:.3f}" fill="{color}"/>')
        for k in (1,*range(10,101,10)):
            text(85+7.3*(k-.5),bottom+20,k,anchor="middle")
    text(450,740,"Shell number from the centre",anchor="middle")
    text(85,781,"Shell 2 in the first 1992 seconds (million K)  ·  control arithmetic",16,weight=620)
    with (folder/"startup.csv").open() as stream:
        first = list(DictReader(stream))
    for v in range(33,49,3):
        line(85,980-10*(v-33),815,980-10*(v-33))
        text(75,985-10*(v-33),f"{v/10:.1f}",anchor="end")
    for i,(n,color) in enumerate(zip((512,1024,2048),colors)):
        points = [(0.,start)]+[(float(r["elapsed"]),float(r["end2"])) for r in first if int(r["n"])==n]
        assert len(points)==1+n//32 and all(3.3e6<=v<=4.8e6 for _,v in points)
        text(90+236*i,811,f"{n//32} accepted steps",16,color=color,weight=650)
        elapsed = points[-1][0]
        path = " ".join(f"{85+730*t/elapsed:.2f},{980-(v/1e4-330):.2f}" for t,v in points)
        print(f'<polyline points="{path}" stroke="{color}" stroke-width="2.3" fill="none"/>')
    for j in range(5):
        text(85+730*j/4,1001,f"{elapsed*j/4:.0f}",anchor="middle")
    text(450,1031,"Elapsed time (seconds)",anchor="middle")
    print("</svg>")


if __name__=="__main__":
    plot(Path(sys.argv[1]))
