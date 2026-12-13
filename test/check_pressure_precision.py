"""Check pressure arithmetic against rational differences and independent replay tables.

python3 -B test/check_pressure_precision.py PATH_TO_STAGES
"""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(root):
    rows = read(root/'pressure.csv')
    cases = [(g,n) for g in ('base','fine') for n in (1,2,4)]
    assert [(r['grid'],int(r['bins'])) for r in rows] == cases
    for row in rows:
        grid = row['grid']
        x = {k:float(v) for k,v in row.items() if k!='grid'}
        end = [s for s in read(root/grid/'momentum.csv')
               if s['bins']==row['bins'] and s['point']=='endpoint'][-1]
        width = read(root.parent/(grid+'.csv'))[-1]
        assert x['time_s']==float(width['time_s'])==float(end['time_s'])
        assert x['face']==float(width['face'])==int(end.get('face',1))
        mass = float(end['eval_g'])
        r = float(width['radius_cm'])
        area = 4*math.pi*r*r
        pl,pr = x['gas_l']+x['turb_l'],x['gas_r']+x['turb_r']
        q = math.ulp(pl)
        assert q==math.ulp(pr) and x['quantum']==area*q/mass
        assert x['units']==(pl-pr)/q
        assert abs(x['nearest_excess'])<=x['quantum']/2
        assert x['pressure']==float(end['pressure'])==area*(pl-pr)/mass
        assert x['excess']==float(end['excess_accel'])
        assert x['ref_excess']==x['excess']+x['eos_shift']
        # Form exact rationals from the binary values before any additions.
        gas = Fraction(x['gas_l'])-Fraction(x['gas_r'])
        turb = Fraction(x['turb_l'])-Fraction(x['turb_r'])
        shift = (gas+turb-Fraction(pl-pr))*Fraction(area)/Fraction(mass)
        assert x['sum_shift']==float(shift)
        if row['bins']=='1':
            vel = read(root.parent/('velocity-'+grid+'.csv'))[-1]
            assert (pl,pr)==(float(width['left']),float(width['right']))
            assert area*(float(gas)+float(turb))/mass==float(vel['pressure_separate'])
        print(grid,row['bins'],'verified')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
