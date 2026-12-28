"""Compare accepted solver calls after first reported 0.1 solar masses."""
import csv
import math
from pathlib import Path
from statistics import median
import sys


def read(path):
    with path.open() as stream:
        return {int(float(r['step'])): r for r in csv.DictReader(stream)}


def compare(name, root, writer):
    other = name == 'nz100'
    solver = read(root / ('steps_eulerian.csv' if other else 'solver.csv'))
    diag = solver if other else read(root / 'diagnostics.csv')
    mass = 'M_star_Msun' if other else 'M_star'
    start = next(i for i in sorted(diag) if float(diag[i][mass]) >= .1)
    rows = []
    elapsed = 0.
    targets = ['40Ms', '0.2Msun']
    for i in range(start+1, min(max(solver), max(diag))+1):
        row = solver[i]
        rows.append(row)
        elapsed += float(row['dt_s'])
        for goal in targets.copy():
            if not (elapsed >= 4e7 if goal == '40Ms' else float(diag[i][mass]) >= .2):
                continue
            targets.remove(goal)
            def values(key):
                return [float(r[key]) for r in rows]
            wall = math.fsum(values('wall_s'))
            retries = [n+e for n,e in zip(values('rejN' if other else 'rejected_newton'),
                                          values('rejE' if other else 'rejected_error'))]
            writer.writerow([name,goal,start+1,i,len(rows),diag[i][mass],diag[i]['T_c'],
                             elapsed,elapsed/35983529874075.22,median(values('dt_s')),
                             wall,wall/len(rows),median(values('wall_s')),elapsed/wall,
                             median(values('niters' if other else 'newton')),sum(retries),
                             sum(w for w,r in zip(values('wall_s'), retries) if r)/wall])
        if not targets:
            return
    raise ValueError(f'{name} has not reached {targets}')


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('run,target,first,last,steps,end_mass_solar,T_K,advance_s,advance_ref_tff,median_dt_s,wall_s,mean_wall_s,median_wall_s,sim_per_wall,median_newton,rejections,retry_step_wall_fraction'.split(','))
    compare('nz100',Path(sys.argv[1]),writer)
    compare('run110',Path(sys.argv[2]),writer)
