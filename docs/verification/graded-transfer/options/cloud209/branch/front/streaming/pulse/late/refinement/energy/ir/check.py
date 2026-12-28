"""Check accepted IR rows and partition the outgoing power. All inputs in cgs."""
import csv
import math
from pathlib import Path
import sys

from central_h2_budget import B

C = 2.99792458e10


def integrate(folder):
    with (folder / 'ir.csv').open() as stream:
        rows = [{key: float(value) for key, value in r.items()} for r in csv.DictReader(stream)]
    if len(rows) != 30:
        raise ValueError("Expected 1, 2, 4 and 8 accepted bins")
    for n in (1, 2, 4, 8):
        stages = [r for r in rows if r['bins'] == n]
        if len(stages) != 2*n:
            raise ValueError("Incomplete schedule")
        for index, r in enumerate(stages):
            if (r['bin'], r['θ']) != (1+index//2, 1. if index%2 else 0.5):
                raise ValueError("Incorrect stage order")
            r['absorption'] = r['right_volume']*r['right_shift']*C*r['right_chi']
            r['history'] = r['right_volume']*r['right_shift']/(r['θ']*r['h'])
            r['next'] = r['next_lab']-r['next_ray']
            r['storage_rate'] = r['storage']/r['h']
            r['balance'] = math.fsum([r['storage_rate'],r['lab_out'],-r['lab_in'],
                                      r['work'],r['exchange'],-r['residual']])
            r['split'] = math.fsum([r['lab_out'],-r['ray_out'],-r['right_increment'],
                                    -r['absorption'],-r['history'],-r['next']])
            # Allow rounding in reconstructing extensive powers from intensities.
            scale = max(abs(r[k]) for k in ('lab_out','ray_out','next_lab','exchange'))
            if not max(abs(r['balance']),abs(r['split'])) <= 128*math.ulp(scale):
                raise ValueError((n,index,r['balance']/scale,r['split']/scale))
        def total(key):
            return math.fsum(r[key]*r['h']*(1+B if r['θ']==.5 else 1) for r in stages)
        yield [int(r['step']),n,*(total(k) for k in (
            'exchange','storage_rate','work','lab_in','lab_out','ray_out',
            'right_increment','absorption','history','next','balance','split'))]


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('step,bins,exchange,storage,work,lab_in,lab_out,ray_out,increment,absorption,history,next,balance,split'.split(','))
    for path in sys.argv[1:]:
        writer.writerows(integrate(Path(path)))
