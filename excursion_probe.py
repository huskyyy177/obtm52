"""One complete catalogue excursion inserted anywhere in a <=12 OBTM solve."""
import argparse

from boundary import get_returns,inverse_perm
from research import interface as q
from run import ROOT,BUILD,read_json,write_json


def tables():
    rot=[bytes(q.apply(q.SYMBOLS,r)[b[0]] for b in q.BLOCKS) for r in q.FRAMES]
    lookup={p:m for m,p in enumerate(q.P)}
    conjugate=[[lookup[q.apply(q.apply(inverse_perm(r),p),r)] for p in q.P] for r in q.FRAMES]
    return rot,conjugate


def catalogue(rot,conj):
    # Store (physical word, final frame). Normalize only after the whole
    # excursion. For an outer suffix f lift it in that frame, or record the
    # single explicit zero-cost rotation in the positive certificate.
    ball=q.outer_ball(5); seed=get_returns(5); macros={}
    moves=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    for h,v in seed.items():
        lb=len(ball[h]) if h in ball else 6
        # A six-turn excursion matching a <=6 HTM action cannot shorten a
        # <=12 path to a target PROVEN to require 13 HTM.
        cost=1+len(v)
        if h in ball and lb<=cost: continue
        if h not in ball and cost==6:
            if any(q.apply(h,a) in ball for a in moves):continue
        w=(q.WIDE2,)+v
        for r,mp in zip(rot,conj):
            y=q.apply(q.apply(inverse_perm(r),h),r);ww=tuple(mp[m] for m in w)
            if y not in macros or len(ww)<len(macros[y]): macros[y]=ww
    # Include the inverse ACTION, permitting a frame correction at the end.
    # A physical word followed by frame F inverts to F^-1 + word^-1; move
    # F^-1 to the end by conjugation (all rotations already enumerated).
    for h,w in list(macros.items()):
        y=inverse_perm(h)
        if y not in macros: raise ValueError('unrepresented inverse action')
        q.require(q.normalize(q.act(q.SYMBOLS,w))==h,'macro replay')
    return macros


def orbit(h,rot):
    return {q.apply(q.apply(inverse_perm(r),v),r) for r in rot for v in (h,inverse_perm(h))}


def replay(a,w,b,expect):
    x=q.act(q.SYMBOLS,a+w); h=q.normalize(x); q.require(h is not None,'excursion does not return')
    matches=[f for f in q.FRAMES if bytes(q.apply(x,f)[bl[0]] for bl in q.BLOCKS)==h]
    q.require(len(matches)==1,'frame ambiguity')
    z=q.act(q.apply(x,matches[0]),b)
    q.require(q.normalize(z)==expect,'physical word replay'); return q.FRAMES.index(matches[0])


def experiment():
    ref=read_json(ROOT/'results/exact_half_tail.json'); rot,cm=tables(); macros=catalogue(rot,cm)
    ball=q.outer_ball(5); small=[(inverse_perm(h),w) for h,w in ball.items() if len(w)<=3]
    moves=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    invmac=[(inverse_perm(t),w) for t,w in macros.items()]
    cases=[]; covered=set()
    for row in ref['rotation_inverse_orbits']:
        h=bytes(row['facelet_permutation']); q.require(row['outcome']=='MISS','expected HTM-13 target')
        hit=None
        for backwards in (False,True):
            goal=inverse_perm(h) if backwards else h
            for x,a in small:
                right=q.apply(x,goal)
                for ti,v in invmac:
                    cap=12-len(a)-len(v)
                    if cap<len(a): continue # reverse covers the other order
                    y=q.apply(ti,right); b=ball.get(y)
                    if b is None and cap>=6:
                        for m,mv in enumerate(moves):
                            shorter=ball.get(q.apply(y,mv))
                            if shorter is not None: b=shorter+q.inverse((m,));break
                    if b is not None and len(b)<=cap:
                        frame=replay(a,v,b,goal)
                        hit={'prefix':q.spell(a),'excursion':q.spell(v),'suffix':q.spell(b),'free_frame':frame,
                             'rep_inverse':backwards,'length':len(a)+len(v)+len(b)};break
                if hit:break
            if hit:break
        images=orbit(h,rot);q.require(len(images)==row['orbit_size'],'orbit size')
        if hit: covered.update(images)
        cases.append({'representative':list(h),'covered_orbit':len(images) if hit else 0,'witness':hit})
    return {'positive_four_cube_obtm_12':len(covered),'one_excursion_actions':len(macros),
            'unproved_for_four_cube_at_12':ref['proved_htm_distance_exactly_13']-len(covered),
            'cases':cases,'global_four_cube_bound_proved':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--write-reference',action='store_true');a=p.parse_args()
    r=experiment();write_json((ROOT/'results' if a.write_reference else BUILD)/'excursion_probe.json',r)
    print(r['positive_four_cube_obtm_12'],'of 24; actions',r['one_excursion_actions'])
