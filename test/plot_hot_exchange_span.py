"""Draw both cumulative costs at accepted clocks. No interpolated simulation samples."""
from csv import DictReader
from math import ceil, fsum
from pathlib import Path
import sys


def plot(path):
    with path.open() as stream:
        rows = list(DictReader(stream))
    keys = (("original","Run 98","#5d6176", "0"),("exchange-matched","Same clocks","#a54318","6 3"),
            ("exchange-free","Adaptive","#006960","2 2"))
    groups = {key:[r for r in rows if r["path"]==key] for key,*_ in keys}
    end, = {float(g[-1]["elapsed_s"]) for g in groups.values()}
    for group in groups.values():
        assert all(float(r["elapsed_s"])==fsum(float(s["dt_s"]) for s in group[:i])
                   for i,r in enumerate(group,1))
    left,right = 65,679
    def X(x):
        return left + x*(right-left)/end
    def label(x,y,s,size=14,align="start",color="#1f3041",weight=400):
        print(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{align}" font-weight="{weight}">{s}</text>')
    def line(x,y,a,b):
        print(f'<path d="M{x} {y} L{a} {b}" stroke="#d5dde6"/>')
    print('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 768 585" font-family="system-ui,sans-serif" role="img">')
    print('<title>Work and energy imbalance over the same physical interval from Run 98 step 1042</title>')
    print('<rect width="100%" height="100%" fill="white" rx="10"/>')
    label(26,33,"Retaining radiation energy increments",22,weight=650)
    label(26,58,"Each dot is an accepted step. Work includes rejected attempts.",15)
    for i,(_,name,color,dash) in enumerate(keys):
        x=72+215*i
        print(f'<path d="M{x} 87 h32" stroke="{color}" stroke-width="3" stroke-dasharray="{dash}"/>')
        label(x+41,92,name,15,color=color,weight=620)
    for y0,key,title,div,tick in ((133,"iterations","Cumulative GMRES iterations",1,500),
                                    (365,"gross_erg","Sum of absolute step energy imbalances (10³⁵ erg)",1e35,2)):
        label(26,y0-10,title,16,weight=620)
        top = ceil(max(float(g[-1][key]) for g in groups.values())/div/tick)*tick
        def Y(v):
            return y0+163*(1-v/top)
        for value in range(0,top+1,tick):
            line(left,Y(value),right,Y(value))
            label(left-9,Y(value)+5,str(value),13,"end")
        for t in [*range(0,int(end),1000),end]:
            line(X(t),y0,X(t),Y(0))
            label(X(t),Y(0)+21,f"{t:.1f}" if t==end else str(t),13,"middle")
        for tag,name,color,dash in keys:
            group=groups[tag]
            segments=[f"M{left} {Y(0)}"]
            for r in group:
                x=X(float(r["elapsed_s"]))
                v=float(r[key])/div
                segments.append(f"H{x:.2f} V{Y(v):.2f}")
            print(f'<path d="{" ".join(segments)}" fill="none" stroke="{color}" stroke-width="2.3" stroke-dasharray="{dash}"/>')
            label(right+10,Y(v)+5,f"{v:.0f}" if div==1 else f"{v:.2f}",14,color=color,weight=650)
            for r in group:
                x=X(float(r["elapsed_s"]))
                v=float(r[key])/div
                print(f'<circle cx="{x:.2f}" cy="{Y(v):.2f}" r="3.5" fill="{color}" stroke="white"><title>{name} · {r["elapsed_s"]} s · {v:g}</title></circle>')
    label(372,575,"Time since step 1042 (s)",15,"middle")
    print("</svg>")


if __name__=="__main__":
    plot(Path(sys.argv[1]))
