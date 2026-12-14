"""Temperature and signed endpoint gas rates for shell 114 and its neighbours."""
from plot import BLUE, RED, data, label, panel

GREEN = "#087664"
ticks = [155,165,175,185,195,205,215,225]
samples = []
for s,line in zip(data("cold/shell.csv"),data("cold/lines.csv"),strict=True):
    assert s["step"]==line["step"] and s["zone"]==line["zone"]==114
    if s["step"]>=92:
        samples.append(dict(s,other=s["other_before_lines"]+line["line_heat"]))


def age(row):
    return row["time_s"]/31557600-295000


print('<svg xmlns="http://www.w3.org/2000/svg" width="820" height="633" '
      'viewBox="0 0 820 633" font-family="Helvetica,Arial,sans-serif">')
print('<rect width="820" height="633" fill="white"/>')
label(32,38,"Heat flows out of the cooling shell",26,bold=True)
label(32,65,"199-shell replay, steps 92–115. Dots mark accepted states.",16)
upper = panel(80,118,686,165,ticks,[0,175,350,525,700],"Temperature (K)",xvalue=age)
for key,name,color,x in (("inner_K","113",GREEN,430),("T_K","114",RED,546),("outer_K","115",BLUE,662)):
    label(x,103,"Shell "+name,16,color=color,bold=True)
    upper(samples,key,color)
lower = panel(80,369,686,165,ticks,[-60,-45,-30,-15,0,15],
              "Heating in shell 114 (erg g⁻¹ s⁻¹)",xvalue=age)
label(432,354,"Convection",16,color=RED,bold=True)
label(570,354,"All other terms",16,color=BLUE,bold=True)
lower(samples,"conv",RED)
lower(samples,"other",BLUE)
label(410,589,"Years since age 295,000 yr",16,"middle",bold=True)
label(410,616,"Negative rates cool the gas. The other terms include the replayed H₂ lines.",15,"middle")
print("</svg>")
