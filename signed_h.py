"""Signed last turns into Kociemba's H and uniform residual-block covers.

With H solved in <=18 and H minus D solved in <=17, a shortest d>0
entry to H can finish by either sign of its last quarter-turn. If D and
D*F2 are disjoint, one endpoint is in H minus D. The tail costs d+17.
"""
import argparse
from collections import defaultdict
from itertools import chain

from boundary import inverse_perm
from boundary_fibres import ORDER, subgroup_masks
from fibre_coverage import outer
from joint_routes import CERT, FAMILY, read_routes, subgroup_tail
from research import interface as q
from research.singmaster import facelets
from run import ROOT, read_json, write_json

REPORT=ROOT/'results'/'signed_h.json'
QUARTERS=(3,5,6,8,12,14,15,17)
HALVES=(4,7,13,16)


def separation():
    mask=subgroup_masks()
    bad={facelets(s) for s in subgroup_tail()}
    moves=[outer((m,)) for m in range(18)]
    q.require(all(q.apply(mask,t)==mask for t in bad),'H exception outside subgroup')
    q.require(tuple(m for m,t in enumerate(moves) if q.apply(mask,t)!=mask)==QUARTERS,'last H quarter')
    halves={m:len(bad & {q.apply(t,moves[m]) for t in bad}) for m in HALVES}
    for m in QUARTERS:
        h=3*(m//3)+1; inv=q.inverse((m,))[0]
        q.require(q.apply(moves[m],moves[h])==moves[inv] and halves[h]==0,'H signed endpoint collision')
    return sorted(bad),[moves[m] for m in HALVES]


def quotient_layers(maximum=2):
    mask=subgroup_masks(); moves=[outer((m,)) for m in range(18)]
    levels=[{mask}]; seen={mask}
    for _ in range(maximum):
        nxt={q.apply(k,m) for k in levels[-1] for m in moves}-seen
        levels.append(nxt);seen.update(nxt)
    return levels


def priced_blocks(moves,levels):
    # z*t is in H*a at distance d exactly when z is in H*a*t^-1.
    best={}
    for cost,ti in moves:
        for d,keys in enumerate(levels):
            price=cost+max(18,17+d)
            for a in keys:
                key=q.apply(a,ti);best[key]=min(best.get(key,price),price)
    return best


def audit():
    bad,halves=separation(); depth=quotient_layers()
    q.require([len(level) for level in depth]==[1,4,50],'H shell count')
    mask=subgroup_masks();sf=q.apply(mask,outer(q.SF_WORD)); identity=bytes(range(54))
    templates=read_json(ROOT/'results/joint_shell_transport.json')[-1]['templates']
    detours=read_json(ROOT/'certificates/joint_shell_five.json')
    sf_caps={r['outward']:r['radius_budget'] for r in read_json(ROOT/'results/joint_shell_blocks.json') if r['complete']}
    shell_totals=defaultdict(int); near_totals=defaultdict(int);shell_rows=[]
    for template, detour in zip(templates,detours,strict=True):
        name=template['outward'];q.require(name==detour['outward'],'template mismatch')
        moves=[(3,identity)]+[(len(q.parse(r['word'])),inverse_perm(outer(q.parse(r['outer'])))) for r in detour['routes']]
        best=priced_blocks(moves,depth)
        if name in sf_caps:best[sf]=min(best.get(sf,sf_caps[name]),sf_caps[name])
        number=template['raw_classes_assigned'];counts={}
        for cap in (20,21,22):
            full={k for k,c in best.items() if c<=cap}
            almost={q.apply(mask,ti) for cost,ti in moves if cost+17<=cap}-full
            counts[str(cap)]={'full':len(full),'additional_except_264':len(almost)}
            shell_totals[str(30+cap)]+=len(full)*number;near_totals[str(30+cap)]+=len(almost)*number
        shell_rows.append({'outward':name,'raw_multiplicity':number,'by_template_budget':counts})
    data=read_json(FAMILY)
    entry_rows=[];entry_totals=defaultdict(lambda:defaultdict(int))
    for cert in chain((read_json(CERT),),data['entries']):
        anchor,routes=read_routes(cert);d=len(anchor)
        best=priced_blocks([(0,inverse_perm(t)) for _,_,_,t in routes],depth)
        cuts={str(c):sum(price<=c for price in best.values()) for c in (18,19)}
        entry_rows.append({'coord':cert['coordinate'],'depth':d,'HTM':cuts})
        for c,number in cuts.items():entry_totals[str(d)][str(17+d+int(c))]+=number
    return {'exceptions':len(bad),'half_turns':[q.spell((m,)) for m in HALVES],
            'checked_neighbours':len(bad)*len(halves),'H_quotient_spheres':[len(v) for v in depth],
            'residuals_per_block':ORDER,'shell3_full_blocks':dict(shell_totals),
            'shell3_additional_except_264':dict(near_totals),'shell3_templates':shell_rows,
            'entry_full_blocks':{d:dict(counts) for d,counts in entry_totals.items()},'ordered_entries':entry_rows}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--write-reference',action='store_true')
    opt=parser.parse_args();out=audit()
    if opt.write_reference:write_json(REPORT,out)
    else:q.require(out==read_json(REPORT),'signed H result mismatch')
    print(out['shell3_full_blocks'],out['shell3_additional_except_264'],out['entry_full_blocks'])
