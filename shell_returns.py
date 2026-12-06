"""Six-move legal returns on the four rigid three-step templates.

The backward frontier stores all distinct labelled patterns obtained by
inverting suffixes that end in a wide turn. If two inverted words give the
same labelled pattern, then either forward word decodes the same relabelling
of that pattern. Full 96-slot equations are checked on all retained paths.
"""
from collections import defaultdict
import argparse

from fibre_coverage import outer
from fibre_witnesses import two_phase
from joint_routes import partition
from junction import rotation_words
from research import interface as q
from research.singmaster import listing
from run import ROOT, read_json, write_json
from slice_orbit import cubie_parities

CERT = ROOT/'certificates'/'shell_six.json'
REPORT = ROOT/'results'/'shell_six.json'


def frontier(state, radius, wide_first=False):
    paths = {state: ()}
    layer = [state]
    for depth in range(radius):
        next_layer = []
        for x in layer:
            for m in range(18 if wide_first and depth == 0 else 0, 36):
                child = q.apply(x, q.P[m])
                if child not in paths:
                    paths[child] = paths[x] + (m,)
                    next_layer.append(child)
        layer = next_layer
    return paths


def find_effects(word, bags, small, prefix=3):
    start = q.act(q.SYMBOLS, q.parse(word))
    effects = {}
    for x, left in frontier(start, prefix).items():
        for right in bags.get(partition(x), ()):
            path = left + right
            if not path or path[-1] < 18:
                continue
            t = q.normalize(q.act(x, right))
            if t is None or (t in small and len(small[t]) <= len(path)-3):
                continue
            if t in effects and len(effects[t]) <= len(path):
                continue
            edge, corner = cubie_parities(t)
            if edge == corner:
                effects[t] = path
    return effects


def audit(regenerate=False):
    missing = read_json(ROOT/'results'/'joint_shell_five.json')['empty']
    backward = frontier(q.SYMBOLS, 3, wide_first=True)
    bags = defaultdict(list)
    for x, path in backward.items():
        bags[partition(x)].append(q.inverse(path))
    small = q.outer_ball(3)
    frame_words = rotation_words()
    by_word = {w: r for r, w in frame_words.items()}
    saved = {} if regenerate else read_json(CERT)
    output, summary = {}, {}
    for word in missing:
        found = find_effects(word, bags, small)
        start = q.act(q.SYMBOLS, q.parse(word))
        if regenerate:
            entries = []
            ts = sorted(found)
            for t, outside in zip(ts, two_phase([listing(t) for t in ts], 22, 150, 8), strict=True):
                w = found[t]
                rotation = next(r for r in q.FRAMES if q.apply(q.act(start,w),r) == q.act(q.SYMBOLS,outside))
                entries.append({'return':q.spell(w),'outer':q.spell(outside),'frame':list(frame_words[rotation])})
        else:
            entries = saved[word]
        observed = {}
        for row in entries:
            w, p = q.parse(row['return']), q.parse(row['outer'])
            r = by_word[tuple(row['frame'])]
            t = outer(p)
            q.require(t not in observed and len(w) == 6 and w[-1] >= 18 and all(m < 18 for m in p), 'six-turn word')
            q.require(q.apply(q.act(start,w),r) == q.act(q.SYMBOLS,p),'six-turn sticker equation')
            observed[t] = len(w)
        q.require(observed == {t:len(w) for t,w in found.items()},'six-turn endpoint inventory')
        output[word] = entries
        summary[word] = len(entries)
        print(word, len(entries), flush=True)
    report = {'maximum_length':6, 'maximum_prefix':3, 'maximum_suffix':3,
              'distinct_reverse_patterns':len(backward), 'reverse_partitions':len(bags),
              'effects_beyond_anchor_ball':summary}
    if regenerate:
        write_json(CERT,output)
        write_json(REPORT,report)
    else:
        q.require(saved == output and read_json(REPORT)==report,'six-turn reference mismatch')
    return report


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--regenerate', action='store_true')
    print(audit(args.parse_args().regenerate))
