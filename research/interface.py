"""Symbolic 4x4 lifts. Moves act on the right, in printed order."""
from __future__ import annotations

import itertools
from math import comb
from collections import deque
from .phase2 import AXIS, CENTERS, MOVES, WINGS, parity, quarter, require

NORMAL = ((0,1,0),(1,0,0),(0,0,1),(0,-1,0),(-1,0,0),(0,0,-1))
EYES = (-3,-1,1,3)
STICKERS = tuple((xyz, n) for n in NORMAL for xyz in itertools.product(EYES, repeat=3)
                 if sum(v*k for v,k in zip(xyz,n)) == 3)
INDEX = {x:i for i,x in enumerate(STICKERS)}
# A distinct symbol per virtual 3x3 facelet. Paired wings have identical
# facelet symbols on a face; the four stickers of a centre block do, too.
KEYS = tuple((tuple(v if abs(v)==3 else 0 for v in xyz),n) for xyz,n in STICKERS)
KEYLIST = tuple(dict.fromkeys(KEYS))
I = bytes(range(96))
SYMBOLS = bytes(KEYLIST.index(k) for k in KEYS)
FACE = bytes(NORMAL.index(n) for _,n in STICKERS)
S3 = (0,1,2,4,6,7,8,9,10,11,13,15,16,17,19,22,25,28,31,34)
WIDE2 = 19 # Uw2
require(len(INDEX)==96 and len(KEYLIST)==54,'sticker count')


def transform_point(v, a, sign, power):
    for _ in range(power):
        v = quarter(v,a,sign)
    return v


def generator(face, power, threshold):
    a = AXIS[face]; s = 1 if face<3 else -1
    out = bytearray(I) # pullback: new slot -> old slot
    for i,(v,n) in enumerate(STICKERS):
        if s*v[a] >= threshold:
            key = transform_point(v,a,s,power),transform_point(n,a,s,power)
            out[INDEX[key]] = i
    return bytes(out)


def apply(x, pull):
    return bytes(map(x.__getitem__,pull))


P = tuple(generator(m//3%6,m%3+1,3 if m<18 else 1) for m in range(36))


def inverse(w):
    return tuple(m-m%3+2-m%3 for m in reversed(w))


def parse(text):
    return tuple(MOVES.index(s) for s in text.split())


def spell(w):
    return ' '.join(MOVES[m] for m in w)


def act(x, w):
    for m in w:
        x = apply(x,P[m])
    return x


def generate_frames():
    frames = [I]; seen = {I}
    rots = (generator(0,1,-3),generator(1,1,-3))
    for x in frames:
        for g in rots:
            y = apply(x,g)
            if y not in seen:
                seen.add(y); frames.append(y)
    require(len(frames)==24,'improper or missing rotation')
    return tuple(frames)


FRAMES = generate_frames()
BLOCKS = tuple(tuple(i for i,k in enumerate(SYMBOLS) if k==j) for j in range(54))
CENTER_SLOT = tuple(next(j for j,(v,n0) in enumerate(KEYLIST)
                         if n==n0 and sum(abs(t)==3 for t in v)==1) for n in NORMAL)


def normalize(x):
    """Return 54 symbols in the original centre frame, or None if split.

    Six correctly placed centre symbols pick a UNIQUE proper rotation. This
    tests pairing, not 3x3 legality; a legal outer word is checked separately.
    """
    if any(any(x[i]!=x[b[0]] for i in b[1:]) for b in BLOCKS):
        return None
    for r in FRAMES:
        if all(x[r[BLOCKS[j][0]]]==j for j in CENTER_SLOT):
            return bytes(x[r[b[0]]] for b in BLOCKS)
    return None


def physical_superflip():
    # Construct by interchanging the two face colours of every edge, not by
    # using the word. The independent 20-turn realization checks this pattern.
    def color(v,n):
        fixed = [i for i in range(3) if abs(v[i])==3]
        if len(fixed)!=2: return NORMAL.index(n)
        other = next(i for i in fixed if not n[i]); v0 = [0,0,0]
        v0[other] = v[other]//3
        return NORMAL.index(tuple(v0))
    return bytes(color(v,n) for v,n in STICKERS)


SUPERFLIP = physical_superflip()
SF_WORD = parse("R L U2 F U' D F2 R2 B2 L U2 F' B' U R2 D F2 U R2 U")


def outer_ball(radius):
    """Shortest words in the (fixed-centre) 3x3 face-turn graph."""
    if not 0<=radius<=5: raise ValueError('outer ball radius: 0..5')
    root = normalize(SYMBOLS); todo = deque([root]); paths = {root:()}
    tables = [normalize(act(SYMBOLS,(m,))) for m in range(18)]
    while todo:
        x = todo.popleft(); path = paths[x]
        if len(path)==radius: continue
        for m,t in enumerate(tables):
            y = apply(x,t)
            if y not in paths:
                paths[y] = path+(m,); todo.append(y)
    return paths


def stage3_coord(pull):
    """Byun/TPR raw (edge,centre) from 96 DISTINCT stickers, not colours.

    Check the physical entrance invariants before discarding piece labels.
    """
    def occupants(slots):
        out=[]
        for xyz in slots:
            homes={STICKERS[pull[i]][0] for i,(v,_) in enumerate(STICKERS) if v==xyz}
            require(len(homes)==1,'torn cubie'); out.append(slots.index(homes.pop()))
        return out
    wings=occupants(WINGS)
    corners=occupants(tuple(itertools.product((-3,3), repeat=3)))
    cslot=occupants(CENTERS)
    cols=[(0,3,2,5,1,4)[j//4] for j in cslot]
    return stage3_parts(wings, cols, parity(corners))


def stage3_parts(wings, cols, corner_parity):
    """Read raw coordinates from a legal physical piece model in the fixed frame."""
    axes=[cols[i]%3 for i in (0,8,16)]
    require(len(set(axes))==3 and all(c%3==axes[i//8] for i,c in enumerate(cols)),
            'centres outside axis assignment')
    require(parity(wings)==0 and sum(i>=12 for i in wings[:12])%2==0,'wing parity')
    fem=(0,2,4,6,1,3,7,5,8,9,10,11)
    a,b=([wings[j+h]%12 for j in fem] for h in (0,12))
    require(len(set(a))==len(set(b))==12,'wing split')
    rel=[b.index(i) for i in a]; require(parity(rel)==0,'relative edge parity')
    e=0; avail=list(range(12))
    for v in rel[:10]:
        e=e*len(avail)+avail.index(v); avail.remove(v)
    frame=1^parity(axes)
    ud,fb,rl=([1^(c//3)^(frame if h==16 else 0) for c in cols[h:h+8]] for h in (0,8,16))
    def split(bits,ref):
        marked=[i for i,b in enumerate(bits) if b!=ref]
        require(len(marked)==4,'unbalanced centre colours')
        return sum(comb(i,r) for r,i in enumerate(marked,1))
    rl12=(0,9,14,23,27,28,41,42,46,55,60,69)
    r=rl12.index(split(rl,ud[7]^fb[7]))
    bit=frame^1^parity(b)^corner_parity
    return e,2*((split(ud,ud[7])*35+split(fb,fb[7]))*12+r)+bit
