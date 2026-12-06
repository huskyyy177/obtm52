"""Generate the edge-class minima for the *published prefix* of the L16 list.

The 16 signed coordinate permutations preserving the right/left axis act on
relative wings by u P^(+/-1) u^-1. numpy is optional, for this import only.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import zipfile
from math import factorial
from pathlib import Path
from research import junction as j, phase2 as p
from run import BUILD, ROOT, read_json

ARCHIVE_SHA='0c25f4e4cdbabc815c4902298609a9c2c7fce71e14574f00c4785f632577323a'
DOI='10.5281/zenodo.24245953'

def symmetries():
    result=[]
    for axes in ((0,1,2),(0,2,1)):
        for signs in itertools.product((1,-1),repeat=3):
            w=[p.WINGS.index(tuple(signs[i]*v[axes[i]] for i in range(3))) for v in p.WINGS]
            swap=w[0]//12
            p.require(all(w[i]//12 == swap for i in range(12)),'split not preserved by symmetry')
            u=tuple(j.FEM.index(w[i]%12) for i in j.FEM)
            p.require(u==tuple(j.FEM.index(w[i+12]%12) for i in j.FEM),'pair slot symmetry')
            result.append((u,swap))
    p.require(len(set(result))==16,'edge symmetries')
    return result

def representatives(last):
    import numpy as np
    result=[]; step=100000; digit=np.arange(12,dtype=np.uint8)
    actions=[(np.array(u,dtype=np.uint8),np.argsort(u),bool(s)) for u,s in symmetries()]
    for lo in range(0,j.NE,step):
        keys=np.arange(lo,min(lo+step,j.NE),dtype=np.uint32);r=keys.copy();n=len(r)
        P=np.empty((n,12),np.uint8);free=np.tile(digit,(n,1));parity=np.zeros(n,np.uint8);rows=np.arange(n)
        for i in range(10):
            div=factorial(11-i)//2;v,r=np.divmod(r,div);parity^=(v&1).astype(np.uint8)
            P[:,i]=free[rows,v]; free[:,:11-i]=np.take_along_axis(free,np.arange(11-i)+(np.arange(11-i)>=v[:,None]),axis=1)
        P[:,10]=free[rows,parity];P[:,11]=free[rows,parity^1];Pi=np.argsort(P,axis=1)
        keep=np.ones(n,dtype=bool)
        for u,ui,swap in actions:
            # Compare lexicographically, which orders even permutations by their rank.
            Q=(Pi if swap else P);equal=np.ones(n,dtype=bool)
            for k in range(10):
                v=u[Q[:,ui[k]]];keep&=~(equal & (P[:,k]>v));equal&=P[:,k]==v
                if not equal.any():break
        result.extend(keys[keep].tolist())
        if len(result)>last:return result[:last+1]
    raise ValueError('representative overflow')

def prefix(z):
    b=z.read('P3_51_BT_r52_campaign/W2/scratch/dvprefix.bin');v=shift=total=0;out=[]
    for x in b:
        v+=(x&127)<<shift
        if x&128:shift+=7;continue
        p.require(v>0,'unsorted L16 prefix');total+=v;out.append(total);v=shift=0
    p.require(not shift and len(out)==1559689 and out[:3]==[1727758,5843544,5846086],'truncated L16 prefix')
    return out

def packed(e,c):return (sum(v<<(i*4) for i,v in enumerate(j.unrank_edge(e)))<<15)|c

def build(archive):
    import numpy as np
    p.require(hashlib.sha256(archive.read_bytes()).hexdigest()==ARCHIVE_SHA,'P3 archive hash')
    with zipfile.ZipFile(archive) as z: cells=prefix(z)
    reps=representatives(cells[-1]//j.NC)
    for rows in json.loads((ROOT/'data/junction_cases.json').read_text())['cases'].values():
        for r in rows:
            if r['cell']<=cells[-1]:p.require(reps[r['cell']//j.NC]==r['e'],'published sample class mismatch')
    # Only these original cell IDs are candidates; adjacent or wrapped cells are not inferred.
    rep_indices=sorted({k//j.NC for k in cells});keys={i:packed(reps[i],0) for i in rep_indices}
    arr=np.fromiter((keys[k//j.NC]+k%j.NC for k in cells),dtype='<u8');arr.tofile(BUILD/'junction_l16prefix.u64')
    print('cells',len(cells),'last',cells[-1],'last rep',reps[-1],'distinct edge classes',len(keys),flush=True)
    return cells,arr

def scan(archive):
    import numpy as np
    from junction import solve_queries
    from research import interface as q
    cells, keys = build(archive)
    center_code = (keys & 32767) // 2 % 12
    indices = np.flatnonzero((center_code == 0) | (center_code == 11))
    filtered = keys[indices]
    classes = []
    cases = []
    queries = []
    for m in (3,12):
        crossing = [i for i,slot in enumerate(j.FEM) if p.WP[m][slot] >= 12]
        want = sum(1 << i for i in crossing)
        image = np.zeros(len(filtered),dtype=np.uint16)
        for i in crossing:
            image |= np.left_shift(1,(filtered >> (15+4*i)) & 15).astype(np.uint16)
        eligible = indices[image == want]
        classes.append(len(eligible))
        for i in eligible:
            key = int(keys[i]); center = key & 32767
            edge = j.rank_edge([(key >> (15+4*k)) & 15 for k in range(12)])
            for quarter in (m,m+2):
                child = j.quarter_landing(edge,center,quarter)
                cases.append((edge,center,int(i),quarter))
                queries.append((*child,13))
    expected=read_json(ROOT/'certificates'/'junction_quarters.json')
    best={}
    for budget in (13,14):
        search=solve_queries([(e,c,budget) for e,c,_ in queries])
        for (e,c,i,m),(status,_,tail) in zip(cases,search,strict=True):
            if status=='HIT': best.setdefault((e,c,i,m),[i,cells[i],e,c,q.spell((m,)+tail)])
    reproduced=[best[case] for case in cases if case in best]
    p.require(reproduced==expected,'changed signed words or missing cases')
    elig={i for _,_,i,_ in cases}
    p.require((len(indices),classes,len(elig),len(queries))==(359323,[711,365],1049,2152),'scan count')
    print('14-turn / 15-turn distinct entries: 18 / 375')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive',type=Path)
    ap.add_argument('--scan',action='store_true',help='re-run every signed 13- and 14-step tail query on the fragment')
    a=ap.parse_args()
    if a.scan: scan(a.archive)
    else: build(a.archive)
