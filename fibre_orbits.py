"""Burnside count for ALL H-cosets under the 16 symmetries that preserve Uw2
up to a proper free rotation. Position order uses physical facelet geometry.
"""
import argparse
from collections import Counter
from itertools import combinations
from research import interface as q
from research.singmaster import SLOTS
from boundary import inverse_perm
from boundary_fibres import ORDER as SUBGROUP_ORDER
from run import ROOT, read_json, write_json

G3=43252003274489856000

def bitperm(bits,p):
    answer=0
    while bits:
        bit=bits&-bits;answer|=1<<p[bit.bit_length()-1];bits^=bit
    return answer

def corner_orbit():
    # Current slots bearing the eight stickers whose home normals are U or D.
    indices=[i for corner in SLOTS[12:] for i in corner];start=tuple(q.KEYLIST[i][1][1]!=0 for i in indices)
    outers=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    trans=[[indices.index(g[i]) for i in indices] for g in outers]
    states=[start];seen={start}
    for co in states:
        for p in trans:
            t=tuple(co[i] for i in p)
            if t not in seen:seen.add(t);states.append(t)
    q.require(len(states)==2187,'incomplete corner action');return indices,seen

def fixed_edges(pi,delta):
    e_slice=0xf00
    even_deltas=Counter(f^bitperm(f,pi) for f in range(4096) if f.bit_count()%2==0)
    invariant=fixed=0
    for four in combinations(range(12),4):
        m=sum(1<<i for i in four)
        if bitperm(m,pi)!=m:continue
        invariant+=1;fixed+=even_deltas[(m^e_slice) if delta else 0]
    return invariant,fixed

def act_coord(pull):
    # pi sends each old slot to its image under the point transformation.
    # The piece in E has F/B as its reference sticker, the other pieces use U/D.
    target=[frozenset(s) for s in SLOTS[:12]]; pi=[];flipped=[]
    for edge in SLOTS[:12]:
        j=target.index(frozenset(pull[s] for s in edge));pi.append(j)
        flipped.append(pull[edge[0]]!=SLOTS[j][0])
    delta=flipped[8]
    q.require(flipped==[False]*8+[delta]*4,'orientation correction depends on more than the E slice')
    return pi,delta

def edge_coordinate(outer):
    sources={i:(j,k) for j,b in enumerate(SLOTS[:12]) for k,i in enumerate(b)}
    mid=flip=0
    for i,(left,right) in enumerate(SLOTS[:12]):
        j,k=sources[outer[left]];q.require(sources[outer[right]]==(j,1-k),'edge torn')
        mid|=(j>=8)<<i;flip|=k<<i
    q.require(mid.bit_count()==4 and flip.bit_count()%2==0,'unreachable edge coordinate');return mid,flip

def audit():
    idx,co=corner_orbit();reflection=bytes(q.INDEX[((-x,y,z),(-a,b,c))] for (x,y,z),(a,b,c) in q.STICKERS)
    frames=(*q.FRAMES,*(q.apply(f,reflection) for f in q.FRAMES));lookup={p:m for m,p in enumerate(q.P)}
    sample=q.normalize(q.act(q.SYMBOLS,q.parse("R U2 F B' R2 D L F2 R B")));em,ef=edge_coordinate(sample)
    rows=[]
    for n,f in enumerate(frames):
        inv=inverse_perm(f);wide=lookup[q.apply(q.apply(inv,q.P[q.WIDE2]),f)]
        if wide not in (19,28):continue
        rot=bytes(q.apply(q.SYMBOLS,f)[bl[0]] for bl in q.BLOCKS);forward=inverse_perm(rot)
        # Conjugation f^-1*g*f transforms positions and home labels by f^-1.
        p,delta=act_coord(forward);new=q.apply(q.apply(forward,sample),rot)
        m=bitperm(em,p);v=bitperm(ef,p)^((0xf00^m) if delta else 0)
        q.require((m,v)==edge_coordinate(new),'full facelets disagree with edge symmetry')
        ct=[idx.index(rot[j]) for j in idx];fixed_co=sum(all(x[i]==x[j] for i,j in enumerate(ct)) for x in co)
        sets,edges=fixed_edges(p,delta)
        rows.append({'frame':n,'improper':n>=24,'exchanges_FB_RL':delta,'fixed_corner_orientations':fixed_co,
                     'fixed_E_sets':sets,'fixed_joint_edge_coordinates':edges,'fixed_cosets':fixed_co*edges})
    allcos=G3//SUBGROUP_ORDER; q.require(2187*2048*495==allcos and len(rows)==16 and rows[0]['fixed_cosets']==allcos,'total quotient')
    s=sum(r['fixed_cosets'] for r in rows);q.require(s%len(rows)==0,'Burnside divisibility')
    return {'right_cosets':allcos,'boundary_preserving_symmetries':16,'fixed_point_sum':s,
            'orbit_representatives':s//len(rows),'symmetries':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--write-reference',action='store_true');args=p.parse_args();r=audit()
    if args.write_reference:write_json(ROOT/'results'/'fibre_orbits.json',r)
    else:q.require(r==read_json(ROOT/'results'/'fibre_orbits.json'),'Burnside reference mismatch')
    print(r['right_cosets'],r['fixed_point_sum'],r['orbit_representatives'],Counter(r0['fixed_cosets'] for r0 in r['symmetries']))
