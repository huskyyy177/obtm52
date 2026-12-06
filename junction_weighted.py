"""Reproduce the positive 15-turn reduction from reverse OBTM seed words."""
from __future__ import annotations

import subprocess
from junction import CERT, solve_queries, verify_identity
from research import junction as j, interface as q, phase2 as p
from run import BUILD, ROOT, binary, read_json


def make_seeds():
    BUILD.mkdir(exist_ok=True)
    rows=[]
    for m in range(36):
        pull=[]
        for action in (p.WP[m],p.CP[m]):
            pull.extend(action.index(i) for i in range(24))
        rows.append(' '.join(map(str,[*pull,p.TOGGLE[m],int(m%3!=1)])))
    tables=BUILD/'junction_physical.txt'
    tables.write_text('\n'.join(rows)+'\n',encoding='ascii',newline='\n')
    seeds=BUILD/'junction_seeds6.txt'
    subprocess.run([binary('junction_seeds'),tables,'6',seeds],check=True)
    return seeds


def experiment():
    source=read_json(ROOT/'data'/'junction_cases.json')['cases']
    tables=j.move_tables();queries=[]
    for key,half in [('xR',4),('xRw',22),('yUw',19),('zFw',25),('xLp',13)]:
        for row in source[key][:4]:
            e,c=row['e'],row['c']
            other=j.transition(e,c,q.S3.index(half),tables)
            queries.extend(((e,c,15),(*other,15)))
    found=[]
    for (e,c,_),(status,_,word) in zip(queries,solve_queries(queries,make_seeds()),strict=True):
        if status=='HIT': found.append(((e,c),q.spell(word)))
    witnesses=[r for r in read_json(CERT)['identities'] if r['kind']=='weighted_entry']
    expected=[(tuple(row['coord']),row['solution']) for row in witnesses]
    p.require(found==expected,'weighted run changed')
    for row in witnesses: verify_identity(row)
    return found

if __name__=='__main__':
    print(experiment())
