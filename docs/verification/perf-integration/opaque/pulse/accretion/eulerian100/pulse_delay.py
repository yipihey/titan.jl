"""Measure the delay of fixed luminosity levels in optically thin infall."""
from pathlib import Path
import sys
from split_interval import FIRST, ck, read, remaining, write
import math

C = 2.99792458e10
LSUN = 3.828e33


def delays(root,last):
    _,start,original = read(ck(root,FIRST),precise=True)
    radii = original["r"]
    times,profiles=[],[]
    for step in range(FIRST,last+1):
        _,clock,d = read(ck(root,step),precise=True)
        if d["r"]!=radii:
            raise ValueError("nonstationary grid")
        times.append(remaining(start,clock))
        profiles.append((d["F_1"],d["F_2"]))
    result=[]
    # Use the same level at all radii. Counting from shell 145 avoids
    # inner sources and the optically thick shock.
    for group,levels in enumerate(((100.,200.,300.),(500.,750.,1000.))):
        for level in levels:
            origin=None
            for j in range(144,len(radii)):
                series=[4*math.pi*radii[j]**2*pair[group][j]/LSUN for pair in profiles]
                if series[0]<=level:
                    break
                i=next((i for i in range(1,len(series)) if series[i]<=level),None)
                if i is None:
                    break
                a,b=times[i-1:i+1]
                arrival=a+(b-a)*(series[i-1]-level)/(series[i-1]-series[i])
                if origin is None:
                    origin=(a,b,arrival)
                travel=(radii[j]-radii[144])/C
                result.append(dict(group=group+1,level_Lsun=level,face=j+1,
                                   radius_cm=radii[j],before_s=a,after_s=b,
                                   arrival_s=arrival,light_s=travel,
                                   lag_s=arrival-origin[2],
                                   lag_min_s=a-origin[1] if travel else 0.,
                                   lag_max_s=b-origin[0] if travel else 0.))
    return result


if __name__=="__main__":
    write(Path(sys.argv[3]),delays(Path(sys.argv[1]),int(sys.argv[2])))
