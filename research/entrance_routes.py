"""Generate physical geodesic routes from a small complete centre sphere."""
from functools import lru_cache
from research import phase2 as p
from research.return_geometry import move, targets

@lru_cache(maxsize=None)
def ball(radius):
    dist={x:0 for x in targets()};layer=set(dist)
    for d in range(1,radius+1):
        layer={move(x,m) for x in layer for m in range(36)}-dist.keys()
        dist.update(dict.fromkeys(layer,d))
    return dist


def routes(x, depth, slack=0):
    """Every shortest word, or all paths of up to depth+slack to the target."""
    dist=ball(depth+slack);p.require(dist[x]==depth,'wrong shell depth')
    records={}
    def visit(y,word,transfer):
        if dist[y]==0:
            a,b,c,sign=y
            frame={255:(24,35),0xff00:(18,29),p.RL:()}[a]
            t=transfer
            for m in frame:
                y2=move((a,b,c,sign),m);a,b,c,sign=y2
                t=tuple(p.WP[m][k] for k in t)
            p.require(a==p.RL and b==p.UD and sign==0 and p.parity(t)==x[-1],'finished route frame')
            sig=(len(word),p.TARGET_C[c],t);records.setdefault(sig,word)
        remaining=depth+slack-len(word)
        if remaining==0:return
        # All moves allowed. Finish rotations cost zero and are first applied
        # only to terminal copies; recursive children use the actual y frame.
        for m in range(36):
            child=move(y,m)
            if dist.get(child,remaining)>=remaining:continue
            visit(child,word+(m,),tuple(p.WP[m][k] for k in transfer))
    visit(x,(),tuple(range(24)))
    return records
