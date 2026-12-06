"""Certified proportions of the entire visible four-cube state space.

A first-phase path of length d followed by the published uniform seven-step
entry bound and the 16 + 20 suffix solves every completion in d + 43 OBTM.
Count the union over all three choices of the distinguished opposite pair.
"""
import argparse
from fractions import Fraction
from math import factorial
import subprocess

from research import interface as q, phase2 as p
from run import BUILD, ROOT, binary, read_json, write_json

REPORT=ROOT/'results/prefix_ball.json'
G4=factorial(8)*3**7*factorial(24)**2//(factorial(4)**6*24)
CENTRES=2*factorial(24)//(factorial(4)**6*2**3*factorial(3))


def targets():
    images=set()
    for r in q.FRAMES:
        position={q.STICKERS[r[i]][0]:q.STICKERS[i][0] for i in range(96)}
        push=[p.CENTERS.index(position[v]) for v in p.CENTERS]
        for split in p.TARGET_C:
            a,b,c=[p.perm_mask(m,push) for m in (p.RL,p.UD,split)]
            images.add((a,p.norm(b,p.FULL^a),p.norm(c,a),0))
    q.require(len(images)==18,'first phase target orbit')
    return sorted(images)


def compute(radius):
    geometry=BUILD/'prefix-ball-geometry.txt';BUILD.mkdir(exist_ok=True)
    inputs=[[*g,sign] for g,sign in zip(p.CP,p.TOGGLE)]+targets()
    geometry.write_text(''.join(' '.join(map(str,row))+'\n' for row in inputs),encoding='ascii')
    result=subprocess.check_output([binary('prefix_ball'),geometry,str(radius)],text=True)
    last,*rest=reversed(result.splitlines());marker,groups,total,covered=last.split()
    q.require(marker=='G','missing exact union')
    layers=[list(map(int,row.split()[1:])) for row in reversed(rest)]
    q.require([r[0] for r in layers]==list(range(radius+1)) and
              sum(r[1] for r in layers)==int(total)==layers[-1][-1],'non-exhaustive ball')
    frac=Fraction(int(covered),CENTRES);number=G4*frac
    q.require(number.denominator==1 and CENTRES==read_json(ROOT/'results/axis_tail.json')['unlabelled_split_triples_with_parity'],
              'visible-state denominators')
    return {'phase1_radius':radius,'obtm_budget':radius+43,'one_axis_spheres':layers,
            'axis_partition_parity_keys':int(groups),'centre_parity_covered':int(covered),'centre_parity_total':CENTRES,
            'fraction_numerator':frac.numerator,'fraction_denominator':frac.denominator,
            'visible_states_covered':int(number),'all_visible_states':G4}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('radius',type=int,nargs='?',default=6)
    parser.add_argument('--write-reference',action='store_true');opt=parser.parse_args();row=compute(opt.radius)
    if opt.write_reference:
        doc=read_json(REPORT) if REPORT.exists() else {};doc[str(opt.radius)]=row;write_json(REPORT,doc)
    else:q.require(row==read_json(REPORT)[str(opt.radius)],'prefix ball reference mismatch')
    print(row)
