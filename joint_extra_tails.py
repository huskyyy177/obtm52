"""Reconstruct supplementary 17-HTM tails on singly represented H translates."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256

from boundary import inverse_perm
from boundary_fibres import subgroup_masks
from fibre_coverage import digest
from fibre_witnesses import two_phase
import joint_routes as j
from research import interface as q
from research.singmaster import facelets,listing
from run import BUILD,ROOT,read_json,write_json


def solve_block(start,anchor,routes,source,threads):
    inv=inverse_perm(routes[source][3]);zs=[q.apply(h,inv) for h in start]
    remaining=list(range(len(zs)));witness={}
    for probes in (100,2500,30000):
        for k,route in enumerate(routes):
            if not remaining: break
            if k==source: continue
            states=[listing(q.apply(zs[i],route[3])) for i in remaining]
            for i,w in zip(remaining,two_phase(states,17,probes,threads)):
                if len(w)>17:continue
                tail=q.inverse(w);q.require(j.physical_tail(zs[i],anchor,route,tail),'proposed tail failed')
                witness[i]=[k,q.spell(tail)]
            remaining=[i for i in remaining if i not in witness]
        if not remaining:break
    return [[i,*witness[i]] for i in sorted(witness)]


def regenerate(threads):
    maps=subgroup_masks(); hard=sorted(j.subgroup_tail()); states=[facelets(s) for s in hard]
    certs=[read_json(j.CERT),*read_json(j.FAMILY)['entries']];blocks=[];words=[]
    for c in certs:
        coord=c['coordinate'];anchor,routes=j.read_routes(c)
        if c!=certs[0] and len(anchor)!=15: continue
        groups=defaultdict(list)
        for k,r in enumerate(routes):groups[q.apply(maps,inverse_perm(r[3]))].append(k)
        count=12 if c==certs[0] else 6
        for group in [v for v in groups.values() if len(v)==1][:count]:
            source=group[0];cache=BUILD/f'joint-extra17-{coord[0]}-{coord[1]}-{source}.json'
            if cache.exists(): rows=read_json(cache)
            else:
                rows=solve_block(states,anchor,routes,source,threads)
                write_json(cache,rows)
            blocks.append({'coord':coord,'source':source,'witnesses':len(rows),'open':len(states)-len(rows)})
            words.extend(f'{i}\t{k}\t{w}\n' for i,k,w in rows)
            print(coord,source,len(rows),flush=True)
    text=''.join(words).encode('ascii')
    (ROOT/'certificates/joint_H17_words.tsv.gz').write_bytes(gzip.compress(text,mtime=0))
    cert={'H_exception_sha256':digest(hard),'word_list_sha256':sha256(text).hexdigest(),'blocks':blocks}
    report=j.transfer_to_subsets(cert,read_json(j.FAMILY));write_json(ROOT/'certificates/joint_H17_blocks.json',cert)
    write_json(ROOT/'results/joint_H17_blocks.json',report);print(report)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--threads',type=int,default=12);args=p.parse_args()
    regenerate(args.threads)
