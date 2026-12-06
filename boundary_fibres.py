"""Complete-fibre translated-ball checks for z in H*a, using Cube20's hcoset.

Standard library, CWEB ctangle and g++. The upstream sources stay in build/.
A physical witness is required for every paid seed. This is an upper-bound
search: a zero bit leaves the corresponding position open at this budget.
"""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.request import urlopen

from research import interface as q
from run import BUILD, ROOT, read_json, write_json

ORDER = 19508428800
CACHE = BUILD/'cube20'
UPSTREAM = 'https://www.cube20.org/src/'
DIGESTS = {
    'cubepos.w':'70f12749bbfebcfb15f827990abeb144c238fd4a33a33a1fa322c8a7fd0c845c',
    'kocsymm.w':'c1d5ca043f4fe4a752f3da6c769a63858ebe67c1fc537909d227d3d3f3c5b8ba',
    'phase1prune.w':'cb7798ebc40019f5a622193dafc1f6597e944ae2e46c614f3f5bd3521e284cc3',
    'hcoset.w':'63675d9cd8bba4d8a45e7f43cb2cace42d7e7bfb84a0e12407deb00d1e68282f',
    'bestsol.h':'52f21d262cae0e03df94810de56b2f17675228182aaa2af7685ad4533988465a',
    'corner_order.h':'6a713aa1d946a9dd4e4c341f0d4d19783a97e23362986ed808bab0a4464081df',
}
MACROS = ROOT/'certificates'/'boundary_macros5.json'

def encode(word):
    return ''.join(q.MOVES[m][0]+str(m%3+1) for m in word)

def prepare():
    CACHE.mkdir(parents=True,exist_ok=True)
    for name, expected in DIGESTS.items():
        path = CACHE/name
        if not path.exists():
            with urlopen(UPSTREAM+name, timeout=60) as stream: data = stream.read()
            q.require(hashlib.sha256(data).hexdigest()==expected,'upstream fingerprint: '+name)
            path.write_bytes(data)
        q.require(hashlib.sha256(path.read_bytes()).hexdigest()==expected,'upstream fingerprint: '+name)
    inc = ROOT/'src'/'boundary_hcoset.inc'
    fingerprint = hashlib.sha256(inc.read_bytes()+Path(__file__).read_bytes()).hexdigest()[:16]
    name = 'boundary_hcoset-'+fingerprint+('.exe' if os.name=='nt' else '')
    output = CACHE/name
    if output.exists() and (CACHE/'hcoset.cpp').exists():
        return output
    # Build in an isolated directory: Windows locks running executables and
    # ctangle writes headers in place. Concurrent generators must not share
    # partially written output. Publish the finished executable last.
    with tempfile.TemporaryDirectory(dir=CACHE,prefix='compile-') as temp:
        stage=Path(temp)
        for source_name in DIGESTS:
            (stage/source_name).write_bytes((CACHE/source_name).read_bytes())
        for name in ('cubepos','kocsymm','phase1prune','hcoset'):
            subprocess.run(['ctangle',name+'.w'],cwd=stage,check=True,stdout=subprocess.DEVNULL)
        text = (stage/'hcoset.cpp').read_text('ascii')
        anchor = 'void search(){\nduration();'
        q.require(text.count(anchor)==1,'unrecognized hcoset search entry')
        text = text.replace(anchor, '#include "boundary_hcoset.inc"\nvoid search(){\n'
                            'if (const char* path = getenv("OBTM_BOUNDARY_SOURCES")) {\n'
                            'run_boundary_cover(path); return;\n}\nduration();')
        # Small-radius diagnostic: decode set bits with the very same index and
        # upstream cubie printer used for holes in a full-size run.
        first=text.index('void showunset(int cperm)');last=text.index('/*:',first)
        printer=text[first:last]
        show=printer.replace('void showunset','void showmarked').replace('pbits[i]!=-1','pbits[i]!=0').replace('~pbits[i]','pbits[i]')
        assert 'void showmarked' in show and '~pbits[i]' not in show
        text=text[:last]+show+text[last:]
        (stage/'boundary_hcoset.cpp').write_text(text,encoding='ascii')
        flags = []
        if os.name=='nt':
            port = stage/'boundary_compat.h'
            port.write_text('#include <cstdlib>\ninline double drand48() { return std::rand() / (double(RAND_MAX)+1); }\n'
                            'inline int ffs(int x) { return __builtin_ffs(x); }\n',encoding='ascii')
            flags = ['-include',port.name]
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-march=native','-fno-strict-aliasing','-std=gnu++17',
                        '-pthread',*flags,'-I',str(inc.parent),'cubepos.cpp','kocsymm.cpp','phase1prune.cpp',
                        'boundary_hcoset.cpp','-o',str(stage/output.name)],cwd=stage,check=True)
        products=[stage/(stem+ext) for stem in ('cubepos','kocsymm','phase1prune','hcoset')
                  for ext in ('.cpp','.h') if (stage/(stem+ext)).exists()]
        if os.name=='nt': products.append(stage/'boundary_compat.h')
        for product in products:
            target=CACHE/product.name
            if not target.exists():
                try: os.link(product,target)
                except FileExistsError: pass
        try: os.link(stage/output.name,output)
        except FileExistsError: pass
    return output

def check_seed(v,t):
    q.require(all(0<=m<36 for m in v) and all(0<=m<18 for m in t),'move alphabet')
    lifted = q.act(q.SYMBOLS,(q.WIDE2,)+v)
    effect = q.act(q.SYMBOLS,t)
    q.require(any(q.apply(lifted,f)==effect for f in q.FRAMES),'invalid seed or frame')

def seed_file(path,seeds):
    for v,t,_ in seeds:
        check_seed(v,t)
    write_sources(path, [(len(v),t,limit) for v,t,limit in seeds])


def write_sources(path,sources):
    lines = [str(len(sources))]
    for cost,t,limit in sources:
        q.require(cost >= 0 and 0 <= limit <= 19 and all(0 <= m < 18 for m in t), 'invalid source')
        lines.append(f'{cost} {limit} {encode(t) or "I"}')
    path.write_text('\n'.join(lines)+'\n',encoding='ascii')

def parse_bitmap_log(output,maxbudget):
    q.require('Verified integrity of phase one pruning data' in output,'pruning checksum')
    data=[list(map(int,row.split()[1:])) for row in output.splitlines() if row.startswith('BOUNDARY ')]
    q.require(bool(data) and all(d==i and k>=0 and n>=0 and left>=0 and n+left==ORDER
                                for i,(d,k,n,left) in enumerate(data)),'incomplete bitmap scan')
    q.require(data[-1][0]==maxbudget or data[-1][-1]==0,'incomplete budget range')
    return data

def enumerate_bits(exe,a,seeds,maxbudget,threads,tag,holes=None,marked=None):
    file = CACHE/(tag+'.sources');seed_file(file,seeds)
    return run_bitmap(exe,a,file,maxbudget,threads,tag,holes,marked)


def run_bitmap(exe,a,file,maxbudget,threads,tag,holes=None,marked=None,explicit_file=None):
    # A nonempty identity spelling avoids the no-argument all-cosets mode.
    cmd = [exe,'-t',str(threads),'-d',str(maxbudget),encode(a) or 'U2U2']
    env={**os.environ,'OBTM_BOUNDARY_SOURCES':str(file)}
    env.pop('OBTM_PRINT_MARKED',None)
    env.pop('OBTM_EXPLICIT_SETUPS',None)
    if explicit_file is not None: env['OBTM_EXPLICIT_SETUPS']=str(explicit_file)
    if holes is not None or marked is not None:
        q.require(holes is None or marked is None,'choose one bitmap diagnostic')
        dump=holes if holes is not None else marked
        extra=['-L',str(maxbudget+1)] if holes is not None else []
        if marked is not None:env['OBTM_PRINT_MARKED']='1'
        cmd[1:1]=[*extra,'-f',str(dump)]
    log = CACHE/(tag+'.log')
    with log.open('w',encoding='ascii') as f:
        subprocess.run(cmd,cwd=CACHE,env=env,stdout=f,check=True)
    return parse_bitmap_log(log.read_text('ascii'),maxbudget)

# Geometry-only membership in H. Corner U/D stickers stay on U/D. Edges
# keep their reference sticker (U/D where present, otherwise F/B), and
# the E-slice contains exactly the four E-slice pieces.
def subgroup_masks():
    flags=[]
    for v,n in q.KEYLIST:
        typ=sum(abs(t)==3 for t in v)
        if typ==3: flag=(typ,bool(n[1]))
        elif typ==2: flag=(typ,v[1]==0, bool(n[1]) if abs(v[1])==3 else bool(n[2]))
        else: flag=(typ,n)
        flags.append(flag)
    return bytes([list(dict.fromkeys(flags)).index(v) for v in flags])

def small_oracle(a,seeds,budget):
    """Complete sets of gamma from unfactored 54-facelet words. Small radii only."""
    mask=subgroup_masks();moves=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    hm=(0,1,2,4,7,9,10,11,13,16)
    sets=[];seen=set()
    for d in range(budget+1):
        # The upstream prepass uses exactly one H-generator, with no self loop.
        fresh={q.apply(h,moves[i]) for h in seen for i in hm}
        for v,t,limit in seeds:
            length=d-len(v)
            if not 0<=length<=limit: continue
            start=q.normalize(q.act(q.SYMBOLS,a+t))
            def walk(g,k,last):
                if not k:
                    if q.apply(mask,g)==mask: fresh.add(g)
                    return
                for m,p in enumerate(moves):
                    face=m//3
                    if face==last or (last>=0 and face%3==last%3 and face<last):continue
                    walk(q.apply(g,p),k-1,face)
            walk(start,length,-1)
        sets.append(fresh);seen=fresh
    return sets

def prepare_two_phase():
    """Optional witness proposer. Offline certificate checking never needs it."""
    port = CACHE/'boundary_compat.h'
    if not all((CACHE/n).exists() for n in ('cubepos.cpp','kocsymm.cpp','phase1prune.cpp')) or (os.name=='nt' and not port.exists()):
        prepare()
    required={'phase2prune.w':'a53774e59f631a4df747b1ffb0b80ade78334ab2f9fc8136938d556b1f338507',
              'twophase.w':'8d04c3b1f10021b07059597234e4896d48995ca4d5ba5dc9ef9fe5e3697b217d'}
    for name,fingerprint in required.items():
        path=CACHE/name
        if not path.exists():
            with urlopen(UPSTREAM+name,timeout=60) as site:data=site.read()
            q.require(hashlib.sha256(data).hexdigest()==fingerprint,'solver source mismatch')
            path.write_bytes(data)
        q.require(hashlib.sha256(path.read_bytes()).hexdigest()==fingerprint,'solver source mismatch')
    exe=CACHE/('twophase-proposer.exe' if os.name=='nt' else 'twophase-proposer')
    if not exe.exists():
        for name in required:subprocess.run(['ctangle',name],cwd=CACHE,check=True,stdout=subprocess.DEVNULL)
        flags=['-include','boundary_compat.h'] if os.name=='nt' else []
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-march=native','-fno-strict-aliasing','-std=gnu++17',
                        '-pthread',*flags,'cubepos.cpp','kocsymm.cpp','phase1prune.cpp','phase2prune.cpp',
                        'twophase.cpp','-o',str(exe)],cwd=CACHE,check=True)
    return exe

def catalogue():
    rows=read_json(MACROS)['improving_macros']
    return [(q.parse(r['return']),q.parse(r['outer'])) for r in rows]

def direct_binary():
    # The original hcoset dispatch remains available in the same executable.
    return prepare()

def direct_block(a,limit,budget,threads,tag,dump=None):
    exe=direct_binary();cmd=[exe,'-t',str(threads),'-S',str(limit),'-d',str(budget)]
    if dump is not None:cmd.extend(['-L',str(budget+1),'-f',str(dump)])
    cmd.append(encode(a));env=os.environ.copy();env.pop('OBTM_BOUNDARY_SOURCES',None)
    out=subprocess.run(cmd,cwd=CACHE,env=env,capture_output=True,text=True,check=True).stdout
    (CACHE/(tag+'.log')).write_text(out,encoding='ascii')
    hits=re.findall(r'Prepass at (\d+) done in .*?; unique (\d+)',out)
    q.require(hits and int(hits[-1][0])==budget and 'Verified integrity of phase one pruning data' in out,'incomplete direct block')
    return int(hits[-1][1])

def oracle_check(exe):
    from boundary import inverse_perm
    from research.singmaster import facelets
    a=q.parse('R U F R'); seeds=[((q.WIDE2,),(),5)]+[(v,t,2) for v,t in catalogue() if len(v)==4][:4]
    dump=CACHE/'small-marked.sing'; layers=enumerate_bits(exe,a,seeds,6,3,'small-marked',marked=dump)
    oracle=small_oracle(a,seeds,6)
    q.require([len(s) for s in oracle]==[r[2] for r in layers],'independent sphere counts')
    base=q.normalize(q.act(q.SYMBOLS,a));right={q.apply(inverse_perm(g),base) for g in oracle[-1]}
    wrong={q.apply(g,base) for g in oracle[-1]}
    printed={facelets(s) for s in dump.read_text('ascii').splitlines()}
    q.require(printed==right and printed!=wrong,'bitmap-to-colouring orientation')
    return len(printed),len(printed&wrong)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--representative',default='F U R B L');p.add_argument('--budget',type=int,default=20)
    p.add_argument('--direct',type=int,default=14);p.add_argument('--macro',type=int,default=10)
    p.add_argument('--cheap',type=int,default=13);p.add_argument('--seeds',type=int,default=587)
    p.add_argument('--threads',type=int,default=12);p.add_argument('--tag',default='boundary-fibre')
    p.add_argument('--oracle',action='store_true',help='compare the complete six-step set in a fixed noncommuting example');args=p.parse_args()
    q.require(0<=args.budget<=21 and 0<=args.seeds<=587 and 1<=args.threads<=32 and
              re.fullmatch(r'[A-Za-z0-9_-]+',args.tag) is not None,'invalid job parameters')
    exe=prepare();a=q.parse(args.representative);q.require(all(m<18 for m in a),'outer representative')
    if args.oracle:
        print('matched and inverse-control overlap:',oracle_check(exe));raise SystemExit
    seeds=[((q.WIDE2,),(),args.direct)]+[(v,t,args.cheap if len(v)==4 or len(t)==8 else args.macro)
                                        for v,t in catalogue()[:args.seeds]]
    layers=enumerate_bits(exe,a,seeds,args.budget,args.threads,args.tag)
    print(layers,flush=True)
