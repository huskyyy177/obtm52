"""Enumerate short returns from reduced-cube * Uw2, and replay their actions."""
from __future__ import annotations

import argparse
import subprocess
from collections import Counter

from research import interface as q
from run import BUILD, binary, write_json


def inverse_perm(h):
    out=bytearray(len(h))
    for i,j in enumerate(h): out[j]=i
    return bytes(out)


def get_returns(radius):
    slots=[i for i,(v,_) in enumerate(q.STICKERS) if sum(abs(z)==3 for z in v)==1]
    table=(q.SYMBOLS,slots,*q.P,*q.FRAMES)
    proc=subprocess.run([binary('interface_returns'),str(radius)],check=True,
                        input='\n'.join(' '.join(map(str,row)) for row in table),
                        capture_output=True,text=True)
    paths={}
    for row in proc.stdout.splitlines():
        left,right=row.split(':'); h=bytes(map(int,left.split())); w=tuple(map(int,right.split()))
        q.require(len(h)==54 and h not in paths and len(w)<=radius and all(0<=m<36 for m in w),
                  'invalid or duplicate return')
        q.require(q.normalize(q.act(q.SYMBOLS,(q.WIDE2,)+w))==h,'invalid symbolic action')
        paths[h]=w
    return paths


def classify(radius=5):
    """All symbolic returns, with exact HTM lengths up to 8, not estimates."""
    if not 1<=radius<=5: raise ValueError('classification radius: 1..5')
    returns=get_returns(radius); ball=q.outer_ball(4)
    layers=[[] for _ in range(5)]
    for h,w in ball.items(): layers[len(w)].append((inverse_perm(h),w))
    def shortest(h):
        if h in ball: return ball[h]
        # A shortest word of length d splits into two shortest halves. For
        # h=a*b the suffix is inv(a)*h, not h*inv(a).
        for d in range(5,9):
            for a_inv,wa in layers[d//2]:
                wb=ball.get(q.apply(a_inv,h))
                if wb is not None and len(wb)==d-d//2: return wa+wb
        raise ValueError('return has no proved HTM expression <=8')
    hist=Counter(); macros=[]
    for h,w in returns.items():
        u=shortest(h); hist[len(w),len(u)]+=1
        if len(w)<=len(u):
            q.require(q.normalize(q.act(q.SYMBOLS,u))==h,'outer witness mismatch')
            macros.append({'return':q.spell(w),'outer':q.spell(u)})
    return {'radius':radius,'distinct_returns':len(returns),
            'by_return_cost_and_htm_distance':[[k,r,n] for (k,r),n in sorted(hist.items())],
            'improving_macros':sorted(macros,key=lambda p:(len(p['return'].split()),p['return']))}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--radius',type=int,choices=range(1,7),default=4)
    ap.add_argument('--outer-radius',type=int,choices=range(5),default=4)
    args=ap.parse_args()
    returns=get_returns(args.radius); ball=q.outer_ball(args.outer_radius)
    hist=Counter((len(w),len(ball[h]) if h in ball else -1) for h,w in returns.items())
    out={'return_radius':args.radius,'outer_ball_radius':args.outer_radius,'histogram':[
        {'return_cost':k,'outer_distance_or_minus1_if_unknown':r,'distinct_actions':n}
        for (k,r),n in sorted(hist.items())]}
    write_json(BUILD/'interface_histogram.json',out)
    print(out)


if __name__=='__main__': main()
