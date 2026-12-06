"""Extract small, pinned inputs without executing third-party code."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import zipfile

from .interface import S3, require, spell

ARCHIVE_SHA='ac1e6db92c7c119808ca92e02ddedade1ea53a111e0246591ce4be776fa9e241'
ROOT='P1_53_OBTM_verification/'


def sha(b): return hashlib.sha256(b).hexdigest()


def extract(archive):
    require(sha(archive.read_bytes())==ARCHIVE_SHA,'unexpected archive digest')
    with zipfile.ZipFile(archive) as z:
        zroot=z.read(ROOT+'SHA256SUMS.txt').decode().splitlines()
        manifest={p.removeprefix('./'):s for s,p in (line.split(None,1) for line in zroot if line.strip())}
        def member(path):
            data=z.read(ROOT+path)
            require(sha(data)==manifest[path],'member digest mismatch'); return data
        log=member('swarm/13_K8/bfs.log').decode()
        routes=json.loads(member('swarm/11_D3/solve_results.json'))
        ids={(e,c):k for k,e,c in json.loads(member('swarm/12_K7/l16_positions.json'))['d16']}
    raw=dict((int(d),int(n)) for d,n in re.findall(r'^RAW depth (\d+) (\d+)$',log,re.M))
    cells={0:1,**{int(d):int(n.replace(',','')) for d,n in
                    re.findall(r'^depth\s+(\d+) [A-Z]+ count\s+([\d,]+)\s+Chen',log,re.M)}}
    require(set(raw)==set(cells)==set(range(17)),'missing stage-3 layer')
    require(sum(cells.values())==440974716000 and sum(raw.values())==7041323520000,'bad stage-3 total')
    cases=[]
    for r in routes:
        if r['length']<15: continue
        e,c=r['e'],r['c']; w=tuple(S3[m] for m in r['moves']); d=r['length']
        require(r['solved'] and r['replay_ok'] and len(w)==d,'invalid witness')
        k=ids.get((e,c)); require(d!=16 or k is not None and k%29400==c,'depth-16 ID')
        cases.append({'e':e,'c':c,'source_depth':d,'cell_id_if_reported':k,'word':spell(w)})
    return {'version_doi':'10.5281/zenodo.24245952','archive_sha256':ARCHIVE_SHA,
            'layers':[{'d':d,'cells':cells[d],'raw':raw[d]} for d in range(17)],'sample_routes':cases}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('zip',type=Path); p.add_argument('out',type=Path)
    a=p.parse_args(); a.out.write_text(json.dumps(extract(a.zip),indent=2)+'\n',encoding='ascii',newline='\n')
