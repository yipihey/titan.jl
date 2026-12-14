"""Compare the actual trial histories on a common clock. Output SVG on stdout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[4]/"scripts"))
from compare_cloud_forces import snapshot
from abn02_density import PC_CM

BLUE,RED = "#116496","#b64515"


def label(x,y,text,anchor="start",size=15,fill="#172c41",bold=False):
    print(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
          f'font-weight="{600 if bold else 400}" fill="{fill}">{text}</text>')


def panel(y,title,axes,values,xticks,yticks,xlabel="Radius (10⁻³ pc)"):
    left,right,bottom = 72,855,y+173
    def scale(a,b,c,d):
        return lambda u:c+(d-c)*(u-a)/(b-a)
    xmap = scale(xticks[0],xticks[-1],left,right)
    ymap = scale(yticks[0],yticks[-1],bottom,y)
    label(left,y-19,title,size=17,bold=True)
    for x in xticks:
        px=xmap(x)
        print(f'<path d="M{px} {y}V{bottom}" stroke="#e0e8ef"/>')
        label(px,bottom+21,x,"middle",14)
    for v in yticks:
        py=ymap(v)
        color = "#70879a" if v==0 else "#d9e2eb"
        print(f'<path d="M{left} {py}H{right}" stroke="{color}"/>')
        label(left-12,py+5,v,"end",14)
    for color,r,s in zip((BLUE,RED),axes,values,strict=True):
        pts = [(xmap(x),ymap(v)) for x,v in zip(r,s,strict=True) if xticks[0]<=x<=xticks[-1]]
        assert pts and all(y<=py<=bottom for _,py in pts)
        line = " ".join(f"{px:.2f},{py:.2f}" for px,py in pts)
        print(f'<polyline points="{line}" fill="none" stroke="{color}" stroke-width="2"/>')
        for px,py in pts:
            print(f'<circle cx="{px}" cy="{py}" r="3.4" stroke="{color}" fill="white" stroke-width="2"/>')
    label((left+right)/2,bottom+45,xlabel,"middle")


def header(title,control,height):
    print(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 {height}" font-family="Helvetica, sans-serif">')
    print('<rect width="100%" height="100%" fill="white"/>')
    label(35,36,"ABN02 red cloud   /   "+title,size=24,bold=True)
    for x,text,color in ((72,control+"    All density samples",BLUE),
                         (440,"Run 59    Four tied samples omitted",RED)):
        print(f'<path d="M{x} 69h26" stroke="{color}" stroke-width="3"/>')
        label(x+36,74,text,fill=color,bold=True)


def plot(parent,subset,step):
    ends = [snapshot(parent,27),snapshot(subset,step)]
    starts = [snapshot(root,0) for root in (parent,subset)]
    assert ends[0].time==ends[1].time and ends[0].time_lo==ends[1].time_lo==0
    assert all(s.state["r"]==ends[0].state["r"] for s in starts+ends)
    r=[x*1e3/PC_CM for x in ends[0].state["r"][1:-1]]
    force = [[v*1e8 for v in s.frame["mom_pressure"][:-1]] for s in starts]
    velocity = [[v/100 for v in s.state["u"][1:-1]] for s in ends]
    header("First outward pulse","Run 54",685)
    panel(130,"Initial pressure acceleration (10⁻⁸ cm s⁻²)",(r,r),force,[8,12,16,20,24,28,32],[-2,0,2,4,6,8,10])
    age = ends[0].time/31557600
    panel(405,f"Radial velocity at {age:,.2f} yr (m/s)",(r,r),velocity,[0,2,4,6,8,10,12],[-40,-30,-20,-10,0,10,20])
    label(72,663,"Positive is outward. Points mark shell faces on the same 200-zone grid. The panels span different radii.",size=14)
    print("</svg>")


if __name__=="__main__":
    plot(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
