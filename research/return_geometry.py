"""Physical opposite-axis projections, their return targets and symmetries."""
from itertools import permutations, product
from research import interface as q, phase2 as p
from prefix_ball import targets


def targets_with_cuts():
    roots = set()
    for r in q.FRAMES:
        physical = {q.STICKERS[r[i]][0]: q.STICKERS[i][0] for i in range(96)}
        c = [p.CENTERS.index(physical[v]) for v in p.CENTERS]
        w = [p.WINGS.index(physical[v]) for v in p.WINGS]
        for split in p.TARGET_C:
            a, b, s = [p.perm_mask(m, c) for m in (p.RL, p.UD, split)]
            roots.add((a, p.norm(b, p.FULL^a), p.norm(s,a), 0, p.norm(p.perm_mask(p.H0,w))))
    p.require(sorted(k[:4] for k in roots) == targets(), 'joint target orbit')
    return sorted(roots)


def move(x, m):
    a, b, c, sign = x
    a = p.CW[m](a)
    return a, p.norm(p.CW[m](b),p.FULL^a), p.norm(p.CW[m](c),a), sign ^ p.TOGGLE[m]


def symmetries():
    roots = set(targets_with_cuts())
    syms = []
    for axes in permutations(range(3)):
        for signs in product((1,-1),repeat=3):
            def action(v): return tuple(sign*v[i] for i,sign in zip(axes,signs))
            cp = [p.CENTERS.index(action(v)) for v in p.CENTERS]
            wp = [p.WINGS.index(action(v)) for v in p.WINGS]
            p.require(p.parity(wp)==0,'spatial wing sign')
            s, u = p.lookup(cp), p.lookup(wp)
            images = {(s(a),p.norm(s(b),p.FULL^s(a)),p.norm(s(c),s(a)),par,p.norm(u(h))) for a,b,c,par,h in roots}
            p.require(images==roots,'spatial symmetry of joint targets')
            for m in range(36):
                conjugate=next((n for n in range(36) if all(cp[p.CP[m][i]]==p.CP[n][cp[i]] for i in range(24))),None)
                p.require(conjugate is not None and all(wp[p.WP[m][i]]==p.WP[conjugate][wp[i]] for i in range(24)), 'joint generator conjugacy')
            syms.append((s,u))
    return syms


def sphere_reps(depth):
    syms=symmetries()
    def canon(x):
        a,b,c,sign=x
        return min((s(a),p.norm(s(b),p.FULL^s(a)),p.norm(s(c),s(a)),sign) for s,_ in syms)
    layer={canon(x) for x in targets()};seen=set(layer);result=[]
    for d in range(depth+1):
        p.require(len(layer)==[4,9,41,406,4421][d], 'enhanced centre sphere')
        result.append(sorted(layer))
        if d!=depth:
            layer={canon(move(x,m)) for x in layer for m in range(36)}-seen
            seen.update(layer)
    return result


def geometry(path):
    rows=[[*c,*w,s] for c,w,s in zip(p.CP,p.WP,p.TOGGLE)]
    rows.extend([list(p.TARGET_C),*targets_with_cuts()])
    path.write_text(''.join(' '.join(map(str,row))+'\n' for row in rows),encoding='ascii')
