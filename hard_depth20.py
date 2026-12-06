"""Emit distinct positive physical witnesses on listed HTM-20 residuals.

Try all rigid symmetries and inversion; explicitly replay the 96 stickers.
The public list's inclusions are useful, its completeness is never assumed.
"""
import argparse
from collections import Counter
import gzip
import hashlib
from pathlib import Path
import zipfile

from boundary import inverse_perm
from hard_probe import ARCHIVE_SHA,H_TOTAL,build_prefix_index
from research import interface as q
from run import BUILD,ROOT,read_json,write_json

def encoded(w): return ''.join(q.MOVES[m][0]+str(m%3+1) for m in w).encode('ascii')
def decoded(s): return tuple('URFDLB'.index(chr(s[i]))*3+s[i+1]-49 for i in range(0,len(s),2))
def inverse_text(s):return b''.join(s[i:i+2] for i in range(len(s)-2,-1,-2)).translate(bytes.maketrans(b'13',b'31'))


def symmetries():
    reflection=bytes(q.INDEX[((-x,y,z),(-a,b,c))] for ((x,y,z),(a,b,c)) in q.STICKERS)
    syms=(*q.FRAMES,*(q.apply(r,reflection) for r in q.FRAMES));lookup={p:m for m,p in enumerate(q.P)}
    mp=[tuple(lookup[q.apply(q.apply(inverse_perm(r),p),r)] for p in q.P) for r in syms]
    q.require(len(set(mp))==48,'spatial symmetry maps');return mp


def normalized_return(v):
    x=q.act(q.SYMBOLS,(q.WIDE2,)+v);h=q.normalize(x);q.require(h is not None,'non-return')
    r=next(f for f in q.FRAMES if q.apply(x,f)==bytes(h[i] for i in q.SYMBOLS))
    # x*r is in the usual centre frame. To omit the physical rotation and
    # accrue zero moves for it, play r*s*r^-1, then normalize once at the end.
    lookup={p:m for m,p in enumerate(q.P)}
    return tuple(lookup[q.apply(q.apply(r,p),inverse_perm(r))] for p in q.P[:18])


def scan_hard(archive):
    q.require(hashlib.sha256(archive.read_bytes()).hexdigest()==ARCHIVE_SHA,'hard list digest')
    cat=read_json(ROOT/'certificates'/'boundary_macros5.json'); ix=build_prefix_index(cat)
    groups={d:{} for d in ix}; internal=set(); sym=symmetries()
    for g,mp in enumerate(sym):
        rev={v:i for i,v in enumerate(mp)}
        for d,paths in ix.items():
            for key,(v,_) in paths.items():
                spell=encoded([rev[m] for m in decoded(key)])
                groups[d].setdefault(spell,[]).append((g,v))
                if d==8:internal.add(spell)
    norm={};best={}; rows=0; matched=set(); internal_count=0
    with zipfile.ZipFile(archive) as z,z.open('htm4.txt') as f:
        for rows,line in enumerate(f,1):
            raw=line.strip();q.require(len(raw)==40,'line length')
            internal_count+=any(raw[i:i+16] in internal for i in range(0,26,2))
            for backwards,s in enumerate((raw,inverse_text(raw))):
                for d,variants in groups.items():
                    hits=variants.get(s[:2*d]);
                    if not hits:continue
                    matched.add(rows);w=decoded(s)
                    for g,v in hits:
                        p=sym[g];u=tuple(p[m] for m in w);solnorm=norm.get(v)
                        if solnorm is None:solnorm=norm[v]=normalized_return(v)
                        final=v+tuple(solnorm[m] for m in u[d:]);n=len(final)
                        q.require(n<=20,'no actual saving')
                        state=q.act(q.FACE,q.inverse(u));old=best.get(state)
                        if old is None or n<old[0]:best[state]=(n,rows,backwards,g,u,final)
    q.require(rows==H_TOTAL,'incomplete source list')
    header='row\tinverse\tsymmetry\touter_solution\tboundary_solution\n'
    records=[f'{i}\t{back}\t{g}\t{q.spell(u)}\t{q.spell(v)}\n' for n,i,back,g,u,v in (best[h] for h in sorted(best))]
    data=(header+''.join(records)).encode('ascii'); hist=Counter(v[0] for v in best.values())
    return data,{'source_sha256':ARCHIVE_SHA,'listed_rows':rows,'different_source_rows_with_witness':len(matched),
                 'physical_residuals_deduplicated':len(best),'achieved_boundary_costs':dict(sorted(hist.items())),
                 'literal_interior_eight_turn_patterns':len(internal),'listed_words_with_interior_hit':internal_count,
                 'certificate_text_sha256':hashlib.sha256(data).hexdigest(),'global_certificate':False}


def verify(data):
    records=data.decode('ascii').splitlines();q.require(records[0]=='row\tinverse\tsymmetry\touter_solution\tboundary_solution','header')
    states=set();hist=Counter();solved={q.apply(q.FACE,r) for r in q.FRAMES}
    for line in records[1:]:
        _,_,_,u,v=line.split('\t');w=q.parse(u);t=q.parse(v)
        q.require(len(w)==20 and all(m<18 for m in w) and len(t)<=20,'cost')
        x=q.act(q.FACE,q.inverse(w));q.require(x not in states,'duplicate initial state');states.add(x)
        q.require(q.act(x,(q.WIDE2,)+t) in solved,'incorrect physical witness');hist[len(t)]+=1
    return hist


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('zip',type=Path,nargs='?');p.add_argument('--write-reference',action='store_true');a=p.parse_args()
    cert=ROOT/'certificates'/'hard_depth20.tsv.gz';report=ROOT/'results'/'hard_depth20.json'
    if a.zip is None:
        data=gzip.decompress(cert.read_bytes());r=read_json(report)
        q.require(hashlib.sha256(data).hexdigest()==r['certificate_text_sha256'],'certificate digest')
        h=verify(data);q.require({str(n):f for n,f in h.items()}==r['achieved_boundary_costs'],'coverage histogram');print(h)
    else:
        data,r=scan_hard(a.zip);q.require(dict(verify(data))==r['achieved_boundary_costs'],'replay histogram')
        (cert if a.write_reference else BUILD/cert.name).write_bytes(gzip.compress(data,mtime=0))
        write_json(report if a.write_reference else BUILD/report.name,r);print(r)
