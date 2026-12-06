"""Compare every raw stage-3 shell through nine with physically priced reductions.

Every extra initial label is backed by a 96-sticker identity into a legal
outer-move state. Stage moves extend that guarantee to every residual in the
new coordinate. The histogram is an upper-bound certificate, not an exact
OBTM distance table. --rebuild recomputes both BFS tables and the histogram.
"""
import argparse
from collections import Counter
import gzip
import json
import subprocess

from fibre_coverage import outer
from junction import rotation_words, search_program, solve_queries
from research import interface as q, junction as j
from research.singmaster import listing
from run import BUILD, ROOT, read_json, write_json

CERT = ROOT/'certificates'/'shell_uniform.json.gz'
REPORT = ROOT/'results'/'shell_uniform.json'
LAYERS = (1,3,34,356,3568,34223,331445,3279289,32869934,322793264)


def unpack_key(key):
    edge = j.rank_edge(tuple((key >> (15+4*i)) & 15 for i in range(12)))
    return edge, key & 32767


def write_candidates():
    from junction_weighted import make_seeds
    source = BUILD/'junction_seeds6.txt'
    if not source.exists():
        source = make_seeds()
    j.write_tables(BUILD/'junction_moves.bin')
    text = subprocess.check_output([search_program(),BUILD/'junction_moves.bin','8','--seed-candidates',source], text=True)
    rows, missing = [], []
    for line in text.splitlines():
        key, cost, code, depth, *indices = map(int,line.split())
        outward = tuple((code >> (6*i)) & 63 for i in reversed(range(cost)))
        anchor = tuple(q.S3[m] for m in indices)
        if depth == -1:
            missing.append((len(rows), unpack_key(key)))
        rows.append([key, anchor, q.inverse(outward)])
    for cap in (10,12,13,14,15,16):
        if not missing: break
        paths = solve_queries([(*coord,cap) for _,coord in missing])
        remaining = []
        for (idx,coord), (status,_,w) in zip(missing,paths,strict=True):
            if status == 'HIT': rows[idx][1] = w
            else: remaining.append((idx,coord))
        missing = remaining
    q.require(not missing,'unanchored candidate')
    effects, paths, rotations = {}, [], rotation_words()
    for key, anchor, w in rows:
        x = q.act(q.SYMBOLS,q.inverse(anchor)+w)
        t = q.normalize(x)
        q.require(t is not None,'split candidate')
        frame = next(r for r in q.FRAMES if q.apply(x,r)==bytes(t[i] for i in q.SYMBOLS))
        index = effects.setdefault(t,len(effects))
        paths.append([key,q.spell(anchor),q.spell(w),index,list(rotations[frame])])
    small = q.outer_ball(3)
    unknown = [t for t in effects if t not in small]
    words = {t:small[t] for t in effects if t in small}
    from fibre_witnesses import two_phase
    for off in range(0,len(unknown),512):
        group = unknown[off:off+512]
        words.update(zip(group,two_phase([listing(t) for t in group],22,40,8),strict=True))
    q.require(all(outer(w)==t for t,w in words.items()),'outer witness mismatch')
    doc = {'outer':[q.spell(words[t]) for t in effects], 'seeds':paths}
    data = json.dumps(doc,ensure_ascii=True,separators=(',',':')).encode('ascii')
    CERT.write_bytes(gzip.compress(data,mtime=0))


def verify_seeds(doc):
    proper = {w:r for r,w in rotation_words().items()}
    effects=[]
    for word in doc['outer']:
        w = q.parse(word)
        q.require(all(m < 18 for m in w), 'invalid seed outer word')
        effects.append(q.act(q.SYMBOLS,w))
    keys, packed = set(), []
    for key, a, v, idx, frame in doc['seeds']:
        anchor, w = q.parse(a), q.parse(v)
        q.require(key not in keys and all(m in q.S3 for m in anchor) and
                  0<len(w)<len(anchor)<=16 and 0<=idx<len(effects),'malformed shell seed')
        keys.add(key)
        pull = q.act(q.I,q.inverse(anchor))
        q.require(q.stage3_coord(pull)==unpack_key(key),'seed coordinate mismatch')
        terminal = q.act(q.apply(q.SYMBOLS,pull),w)
        q.require(q.apply(terminal,proper[tuple(frame)])==effects[idx],'seed sticker identity failed')
        code=0
        for m in q.inverse(w):code=(code<<6)|m
        packed.append(f'{key} {len(w)} {code}\n')
    return packed


def compare(packed):
    BUILD.mkdir(exist_ok=True)
    seeds = BUILD/'shell-uniform-verified.txt'
    seeds.write_text(''.join(packed),encoding='ascii')
    tables=BUILD/'junction_moves.bin'
    j.write_tables(tables)
    text = subprocess.check_output([search_program(),tables,'9','--compare-shells',seeds],text=True)
    hist = [Counter() for _ in LAYERS]
    for line in text.splitlines():
        depth, cost, count = map(int,line.split())
        q.require(0<=cost<=depth<len(hist) and count>=0,'invalid comparison cell')
        if count: hist[depth][cost]=count
    q.require(tuple(map(Counter.total,hist))==LAYERS,'ordinary shell sizes disagree')
    shells=[]
    for d,h in enumerate(hist):
        counts={str(b):sum(n for c,n in h.items() if c+17+16-d+20<=b) for b in (52,51,50,49,48)}
        shells.append({'depth':d,'raw':LAYERS[d],'certified_reduction_cost':dict(sorted(h.items())),
                       'uniform_coordinates_with_worst_prefix':counts})
    return {'stage3_source_radius':9,'verified_seed_count':len(packed),
            'residuals_per_raw_coordinate':43252003274489856000, 'shells':shells}


def audit(rebuild=False,regenerate=False):
    if regenerate: write_candidates()
    doc=json.loads(gzip.decompress(CERT.read_bytes()))
    packed=verify_seeds(doc)
    if rebuild or regenerate:
        report=compare(packed)
        if regenerate:write_json(REPORT,report)
        # JSON object keys in the histogram are strings after serialisation.
        q.require(json.loads(json.dumps(report))==read_json(REPORT),'shell histogram differs')
    return read_json(REPORT)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true')
    parser.add_argument('--regenerate',action='store_true')
    a=parser.parse_args()
    print(audit(a.rebuild,a.regenerate)['shells'][-1])
