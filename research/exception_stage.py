"""Stage-3 coordinates for all completions of an exceptional full centre layout."""
from research import phase2 as p, junction as j
from research.entrance_inventory import unrank
from research.replay import deposit

def physical_components(case, split_b, split_d, rank, word):
    """Return the 3-stage wing coordinate, three marked halves, current axis
    assignment, and the common contribution to the remaining parity bit."""
    a,b,c,sign=case
    remaining=p.FULL^a^b
    axes=[a,b,remaining]
    halves=[c,deposit(p.SPLITS[split_b],b),deposit(p.SPLITS[split_d],remaining)]
    labels=[0]*24
    pairs=unrank(rank)
    for index,(left,right) in enumerate(pairs):
        labels[left]=index
        labels[right]=index+12
    if p.parity(labels)!=sign:
        left,right=pairs[0]
        labels[left],labels[right]=labels[right],labels[left]
    distinguished=a
    for m in word:
        distinguished=p.CW[m](distinguished)
    frame={255:(24,35),65280:(18,29),p.RL:()}[distinguished]
    corner_change=0
    for m in (*word,*frame):
        axes=[p.CW[m](x) for x in axes]
        halves=[p.CW[m](x) for x in halves]
        nxt=[0]*24
        for source,target in enumerate(p.WP[m]):
            nxt[target]=labels[source]
        labels=nxt
        corner_change^=int(m%3!=1)
    p.require(p.parity(labels)==0 and sum(x>=12 for x in labels[:12])%2==0,'illegal physical entrance')
    order=[axes.index(mask) for mask in (255,65280,p.RL)]
    marked=[halves[axis]>>(8*block) for block,axis in enumerate(order)]
    a_side,b_side=([labels[slot+h]%12 for slot in j.FEM] for h in (0,12))
    p.require(set(a_side)==set(b_side)==set(range(12)),'wing cut does not separate the pairs')
    relative=[b_side.index(x) for x in a_side]
    j.rank_edge(relative)
    edge=sum(value<<(4*i) for i,value in enumerate(relative))
    return edge,marked,order,p.parity(b_side)^corner_change


def keys_for_layout(case, split_b, split_d, rank, word):
    edge,(u,f,r),_,_=physical_components(case,split_b,split_d,rank,word)
    centres={j.center_rank(u,f,r^flip,bit) for flip in (0,255) for bit in (0,1)}
    p.require(len(centres)==4,'centre fibre cardinality')
    return sorted((edge,c) for c in centres)

