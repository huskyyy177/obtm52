"""Probe a SEPARATE known-hard list, never an input to global certification."""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from pathlib import Path
import zipfile

from boundary import inverse_perm
from global_bound import verified_macros
from research import interface as q
from run import BUILD, ROOT, read_json, write_json

ARCHIVE_SHA='ca043375c9dee63e14bad5a35fd08be8d9402ddd00878c4731757fc634753238'
H_TOTAL=1130279


def build_prefix_index(catalog):
    verified_macros(catalog['improving_macros'])
    costs={q.normalize(q.act(q.SYMBOLS,q.parse(r['outer']))):q.parse(r['return'])
           for r in catalog['improving_macros']}
    # Every geodesic spelling of every improving endpoint, not just its first
    # witness. This tests contiguous initial/final segments of the LISTED word.
    ball=q.outer_ball(4); layers=[[] for _ in range(5)]
    for h,w in ball.items(): layers[len(w)].append(h)
    turns=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    to_parent=[inverse_perm(x) for x in turns]
    def spellings(h):
        d=len(ball[h]); ws=[()]
        if not d: return ws
        return [v+(m,) for m,t in enumerate(to_parent)
                if (y:=q.apply(h,t)) in ball and len(ball[y])==d-1 for v in spellings(y)]
    split_cache={}
    def words(h):
        if h not in split_cache: split_cache[h]=spellings(h)
        return split_cache[h]
    inverse={h:inverse_perm(h) for h in ball}
    codec=lambda w: ''.join(q.MOVES[m][0]+str(m%3+1) for m in w).encode('ascii')
    indexes={}
    for r in catalog['improving_macros']:
        u=q.parse(r['outer']); h=q.normalize(q.act(q.SYMBOLS,u)); v=costs[h]
        d=len(u); k=d//2; index=indexes.setdefault(d,{})
        for a in layers[k]:
            b=q.apply(inverse[a],h)
            if b not in ball or len(ball[b])!=d-k: continue
            for x in words(a):
                for y in words(b): index[codec(x+y)]=(v,d)
    return indexes


def scan(archive,catalog):
    q.require(hashlib.sha256(archive.read_bytes()).hexdigest()==ARCHIVE_SHA,'hard list archive digest')
    indexes=build_prefix_index(catalog); flip=bytes.maketrans(b'13',b'31')
    def rev(s): return b''.join(s[k:k+2] for k in range(len(s)-2,-1,-2)).translate(flip)
    def decode(s): return tuple('URFDLB'.index(chr(s[i]))*3+s[i+1]-49 for i in range(0,len(s),2))
    # For solution u, the tested entry is inverse(u) * Uw2; testing also
    # the inverse solution is an explicitly DIFFERENT residual state.
    hist=Counter(); examples={}; total=0
    with zipfile.ZipFile(archive) as z, z.open('htm4.txt') as f:
        for n,line in enumerate(f,1):
            s=line.strip(); q.require(len(s)==40,'line is not a 20-turn word'); total=n
            for direction,u in (('listed_as_solution',s),('inverse_as_solution',rev(s))):
                best=21; take=None
                for d,index in indexes.items():
                    opt=index.get(u[:2*d])
                    if opt and 20-d+len(opt[0])<best:
                        best=20-d+len(opt[0]); take=opt[0],d
                hist[best]+=1
                if take is None or best in examples: continue
                v,d=take; w=decode(u); full=v+w[d:]
                examples[best]={'line_one_based':n,'direction':direction,'outer_solution':q.spell(w),
                                'boundary_solution':q.spell(full),'return':q.spell(v),'replaced':d}
    q.require(total==H_TOTAL,'wrong hard-list line count')
    for n,r in examples.items(): verify_example(n,r)
    return {'source_archive_sha256':ARCHIVE_SHA,'listed_rows':total,
            'tests_counted_with_multiplicity':2*total,
            'catalogued_geodesic_spellings_by_length':{k:len(v) for k,v in sorted(indexes.items())},
            'best_upper_bound_found_histogram':dict(sorted(hist.items())),
            'examples':dict(sorted(examples.items())),
            'global_certificate':False}


def verify_example(n,r):
    w=q.parse(r['outer_solution']); v=q.parse(r['boundary_solution'])
    q.require(len(w)==20 and all(m<18 for m in w) and len(v)==n,'bad example length')
    y=q.act(q.FACE,q.inverse(w)+(q.WIDE2,)+v)
    q.require(any(q.apply(y,f)==q.FACE for f in q.FRAMES),'hard-case replay fails')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('zip',type=Path)
    ap.add_argument('--write-reference',action='store_true'); a=ap.parse_args()
    report=scan(a.zip,read_json(ROOT/'certificates'/'boundary_macros5.json'))
    write_json((ROOT/'results' if a.write_reference else BUILD)/'hard_probe.json',report)
    print(report)
