"""Exact obstruction test: allow arbitrary initial OBTM turns and a free frame,
then solve using the 20 stage turns. No geodesicity of the prefix is assumed.
"""
from __future__ import annotations
from collections import Counter
from itertools import product
from boundary import inverse_perm
from junction import CERT, solve_queries
from research import interface as q
from run import BUILD, ROOT, read_json, write_json


def oriented_alphabets():
    """Use one representative for each conjugate of the stage alphabet.

    If two frames give the same alphabet, their difference normalizes it.
    Proper spatial rotations preserve the target set of legal reductions.
    """
    orbits={}
    for frame in q.FRAMES:
        ri=inverse_perm(frame);conjugated={m for m in range(36) if
            q.apply(q.apply(ri,q.P[m]),frame) in {q.P[t] for t in q.S3}}
        key=frozenset(conjugated);orbits.setdefault(key,[]).append(frame)
    q.require(len(orbits)==3 and all(len(v)==8 for v in orbits.values()),'oriented alphabets')
    return [(k,v[0]) for k,v in orbits.items()]


def entries(start, k, orientations):
    stats=Counter();landings={}
    for w in product(range(36),repeat=k):
        state=q.act(start,w)
        for alphabet,frame in orientations:
            stats['word_frame_pairs']+=1
            if w and w[-1] in alphabet:
                stats['last_move_absorbed']+=1
                continue
            try: e,c=q.stage3_coord(q.apply(state,frame))
            except ValueError:
                stats['outside']+=1;continue
            stats['landed']+=1
            landings.setdefault((e,c),(w,q.FRAMES.index(frame)))
    return landings,dict(stats)


def experiment(maxprefix=2):
    data=read_json(CERT)
    row=next(r for r in data['stage_anchors'] if r['coord']==[1040693,19189]);a=q.parse(row['word'])
    orientations=oriented_alphabets()
    report={'metric':'OBTM','stage_anchor':row,'all_fixed_frame_turns':36,'all_proper_frames':24,
            'distinct_after_conjugating_stage_alphabet':len(orientations),'max_arbitrary_prefix':maxprefix,'runs':{}}
    jobs={}
    for name,rewind,budget in [('entry',(),15),('common_predecessor',q.parse("R'"),16)]:
        start=q.act(q.I,q.inverse(a)+rewind);bag={};st=[]
        for k in range(maxprefix+1):
            landed,stats=entries(start,k,orientations);stats['distinct_raw_landings']=len(landed)
            for (e,c),(word,frame) in landed.items():
                if (e,c) in bag:continue
                query=e,c,budget-k;bag[e,c]={'query':query,'prefix':q.spell(word),'frame_index':frame}
                jobs.setdefault(query,len(jobs))
            st.append(stats)
        report['runs'][name]={'rewind':q.spell(rewind),'budget_to_reduction':budget,'layers':st,
                              'distinct_raw_landings_all_lengths':len(bag),'candidates':list(bag.values())}
    results=solve_queries(list(jobs));
    for rec in report['runs'].values():
        hits=[]
        for cand in rec.pop('candidates'):
            status,_,tail=results[jobs[cand['query']]]
            if status=='HIT':hits.append({**cand,'tail':q.spell(tail)})
        rec['hits']=hits
    report['distinct_queries_both_runs']=len(jobs)
    return report

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--publish',action='store_true');args=ap.parse_args()
    report=experiment();out=(ROOT/'results' if args.publish else BUILD)/'junction_obstruction.json';write_json(out,report)
    for key,v in report['runs'].items(): print(key,v['distinct_raw_landings_all_lengths'],'landings,',len(v['hits']),'solutions')
