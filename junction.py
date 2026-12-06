"""Read and verify fixed-frame word certificates; standard-library only.

Heavy searches are optional. They use a C++20 x86-64 build with BMI2,
SSSE3, SSE4.1 and OpenMP. They never use an external distance table.
"""
from __future__ import annotations

import argparse
from collections import Counter
import os
from pathlib import Path
import subprocess

from research import interface as q, junction as j, phase2 as p
from research.junction_domain import global_quarter_domain
from run import BUILD, ROOT, read_json, write_json

CERT = ROOT/'certificates'/'junction.json'
RESULT = ROOT/'results'/'junction.json'


def rotation_words():
    generators = (q.generator(0,1,-3), q.generator(1,1,-3))
    words = {q.I: ()}
    for rotation in q.FRAMES:
        for f, g in enumerate(generators):
            words.setdefault(q.apply(rotation,g), words[rotation]+(f,))
    return words


def verify_identity(row):
    anchor, undo, solve, effect = (q.parse(row[k]) for k in ('anchor','rewind','solution','outer_effect'))
    p.require(all(m in q.S3 for m in anchor) and len(anchor)==16, 'stage anchor')
    p.require(len(undo)<=1 and all(m<18 for m in effect), 'effect/rewind alphabet')
    y = q.act(q.I,q.inverse(anchor))
    p.require(q.stage3_coord(y)==tuple(row['coord']), 'anchor coordinate')
    x = q.act(y,undo)
    correction = tuple(row['rotation'])
    p.require(all(f in (0,1) for f in correction), 'improper rotation')
    rotation = next((r for r,w in rotation_words().items() if w==correction),None)
    p.require(rotation is not None,'rotation not in stated normal form')
    actual = q.act(q.SYMBOLS,q.inverse(anchor)+undo+solve)
    p.require(q.apply(actual,rotation)==q.act(q.SYMBOLS,effect), 'symbolic identity failed')
    p.require(q.stage3_coord(q.act(x,solve))==(0,0),'target coordinate')
    p.require(row['prefix_cost'] in (16,17) and row['prefix_cost']==17-len(undo),'prefix cost')
    if row['kind']=='quarter_entry':
        p.require(len(solve)==14 and not undo and solve[0] in (3,5,12,14),'side-entrance certificate')
        p.require(j.quarter_landing(*row['coord'],solve[0])==q.stage3_coord(q.act(y,(solve[0],))),'quarter landing on legal lift')
    if row['kind']=='predecessor':
        try: coord=list(q.stage3_coord(x))
        except ValueError: coord=None
        p.require(coord==row['predecessor_coord'],'predecessor entrance')
    return row['prefix_cost']+len(solve)+20


def verify_quarters(rows, tables):
    by_cost={14:set(),15:set()}
    sign_hits=Counter()
    tested=set()
    for ordinal,cell,e,c,text in rows:
        word=q.parse(text)
        p.require(0<=ordinal<1559689 and cell%j.NC==c and 0<=cell<=38083742676,'published cell')
        p.require(len(word) in (14,15) and word[0] in (3,5,12,14) and
                  all(m in q.S3 for m in word[1:]), 'quarter word')
        key=(e,c,word[0])
        p.require(key not in tested,'duplicate signed quarter'); tested.add(key)
        nxt=j.quarter_landing(e,c,word[0])
        for m in word[1:]: nxt=j.transition(*nxt,q.S3.index(m),tables)
        p.require(nxt==(0,0),'quarter word replay')
        for budget in (14,15):
            if len(word)<=budget:
                by_cost[budget].add((e,c));sign_hits[budget]+=1
    return ({str(k):v for k,v in sorted(sign_hits.items())},
            {str(k):len(v) for k,v in by_cost.items()})


def verify(data):
    T=j.move_tables(); anchors={}
    counts=verify_quarters(read_json(ROOT/'certificates'/'junction_quarters.json'),T)
    p.require(counts==(data['scan']['qualifying_signs_by_total_budget'],
                       data['scan']['distinct_inputs_by_total_budget']), 'quarter counts')
    for row in data['stage_anchors']:
        coord=tuple(row['coord']);w=q.parse(row['word'])
        p.require(coord not in anchors and len(w)==16 and all(m in q.S3 for m in w),'duplicate/bad anchor')
        y=q.act(q.I,q.inverse(w));p.require(q.stage3_coord(y)==coord,'stage replay')
        anchors[coord]=w
    for case in data['obstructions']:
        a,b=map(tuple,case['coords']);m,=q.parse(case['last_move']);h=m-m%3+1
        p.require(a in anchors and b in anchors and j.transition(*a,q.S3.index(h),T)==b,'unlinked pair')
        y=q.act(q.I,q.inverse(anchors[a]));x=q.act(y,q.inverse((m,)))
        p.require(q.act(x,(m,))==y and q.stage3_coord(q.act(x,q.inverse((m,))))==b,'quarter sign replay')
        # The least prefix to the fixed-frame entrance can only end here if the predecessor is outside.
        try: coord=list(q.stage3_coord(x))
        except ValueError: coord=None
        p.require(case['predecessor_coord']==coord,'obstruction predecessor')
    histogram=Counter()
    for row in data['identities']:
        p.require(anchors[tuple(row['coord'])]==q.parse(row['anchor']),'identity anchor')
        histogram[(row['kind'],verify_identity(row))]+=1
    short=[tuple(r['coord']) for r in data['identities'] if r['kind']=='quarter_entry']
    p.require(len(short)==len(set(short)),'duplicated quarter-entry coordinate')
    return {'metric':'OBTM','external_global_baseline':53,'global_52':'OPEN','global_51':'OPEN',
            'exact_stage_depth16_coordinates_in_search':len(anchors),
            'half_turn_pairs_replayed':len(data['obstructions']),
            'physically_replayed_fibre_identities':len(data['identities']),
            'by_route_global_budget':{f'{kind}/{cap}':v for (kind,cap),v in sorted(histogram.items())},
            'global_fixed_frame_one_step_domain':global_quarter_domain(),
            'quarter_entry_experiment':data['scan']}


def search_program():
    exe=BUILD/('junction_search.exe' if os.name=='nt' else 'junction_search')
    source=ROOT/'src'/'junction_search.cpp';header=source.with_name('junction_geometry.hpp')
    if not exe.exists() or exe.stat().st_mtime_ns<max(source.stat().st_mtime_ns, header.stat().st_mtime_ns):
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++20','-O3','-Wall','-Wextra','-mbmi2','-mssse3',
                        '-msse4.1','-fopenmp',str(source),'-o',str(exe)],check=True)
    return exe


def solve_queries(queries, seeds=None):
    BUILD.mkdir(exist_ok=True);tables=BUILD/'junction_moves.bin';j.write_tables(tables)
    cmd=[str(search_program()),str(tables),'8']
    if seeds: cmd.append(str(seeds))
    def pack(e):return sum(x<<(4*i) for i,x in enumerate(j.unrank_edge(e)))
    text=''.join(f'{pack(e)} {c} {budget}\n' for e,c,budget in queries)
    run=subprocess.run(cmd,input=text,text=True,stdout=subprocess.PIPE,check=True,
                       env={**os.environ,'OMP_NUM_THREADS':os.environ.get('OMP_NUM_THREADS','8')})
    lines=run.stdout.splitlines();p.require(len(lines)==len(queries),'search output length')
    records=[]
    for line in lines:
        status,nodes,*word=line.split();p.require(status in ('HIT','MISS') and int(nodes)>0,'search output')
        moves=tuple(q.S3[m] if m<20 else m-20 for m in map(int,word))
        records.append((status,int(nodes),moves))
    return records


def confirm_depth(data):
    queries=[(*row['coord'],15) for row in data['stage_anchors']]
    for s,n,w in solve_queries(queries):
        p.require(s=='MISS' and n==242978384 and not w,'unexpected stage route <=15')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--exact',action='store_true',help='independently exclude every stage-3 solution through depth 15')
    args=ap.parse_args();data=read_json(CERT);summary=verify(data)
    p.require(summary==read_json(RESULT),'published summary has changed')
    if args.exact:confirm_depth(data)
    print('symbolic identities:',summary['physically_replayed_fibre_identities'],summary['by_route_global_budget'])
    print('whole cube: 53 (external); 52 / 51 open')
