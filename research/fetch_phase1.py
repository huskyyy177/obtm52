"""Fetch the published 3.45 GB first-stage table with authenticated release parts."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
from urllib.request import Request,urlopen
import time
import os
from urllib.parse import urlsplit

ROOT=Path(__file__).resolve().parents[1];D=ROOT/'build'/'prefix-distance-parts';D.mkdir(parents=True,exist_ok=True)
BASE='https://github.com/AnanasClassic/4x4x4-obtm-54-research/releases/download/proof-artifacts-v1/'
PARTS=[(1992294400,'277656dcddbd0d19128f1cb67793f75927344bc4aa81e8946abc18e6c3d2cdd5'),
       (1458951663,'296286018fbb37f0ea3b8a10b620d4f4143e7a648848069002d09ccdb8415288')]
TOTAL='c7dc31621c3b6b398bd223dd5cd768d11d510eafcab10375900309dbe4b771c2'
CHUNK=8*1024*1024

def fetch(i,first,asset_url=None):
    size,_=PARTS[i];end=min(size,first+CHUNK)-1;path=D/f'{i}-{first:010d}';length=end-first+1
    if path.is_file() and path.stat().st_size==length:return
    for attempt in range(12):
        try:
            url=(asset_url + f'&partoffset={first}&attempt={attempt}' if asset_url else
                 BASE+f'all_distances.nibble.part-{i:02d}.bin?range={first}-{end}&try={attempt}')
            req=Request(url,headers={'Range':f'bytes={first}-{end}','User-Agent':'Mozilla/5.0'})
            with urlopen(req,timeout=55) as r:
                if r.status!=206 or r.headers.get('Content-Range')!=f'bytes {first}-{end}/{size}':raise ValueError('range response mismatch')
                data=r.read(length+1)
            if len(data)!=length:raise ValueError('range length mismatch')
            tmp=path.with_suffix(f'.{os.getpid()}.part');tmp.write_bytes(data);tmp.replace(path);return
        except (OSError,ValueError) as e:
            if attempt==11:raise
            if attempt in (2,7):print('retry',i,first,type(e).__name__,str(e)[:85],flush=True)
            time.sleep(min(5,1+attempt))

def main():
    dest=ROOT/'build'/'phase1-all-distances.nibble'
    if dest.is_file():
        from hashlib import file_digest
        with dest.open('rb') as stream:
            if file_digest(stream,'sha256').hexdigest()==TOTAL:
                print(dest,TOTAL,flush=True);return
    jobs=[(i,pos) for i,(size,_) in enumerate(PARTS) for pos in range(0,size,CHUNK)]
    # Resolve each release redirect once. The signed URLs live only in memory.
    resolved=[]
    for i,_ in enumerate(PARTS):
        url=BASE+f'all_distances.nibble.part-{i:02d}.bin'
        request=Request(url,headers={'Range':'bytes=0-15','User-Agent':'Mozilla/5.0'})
        for attempt in range(8):
            try:
                with urlopen(request,timeout=25) as response:
                    if response.status!=206 or urlsplit(response.geturl()).hostname!='release-assets.githubusercontent.com':
                        raise ValueError('unexpected release endpoint')
                    resolved.append(response.geturl())
                break
            except OSError:
                if attempt==7:raise
                time.sleep(min(30,2**attempt))
    with ThreadPoolExecutor(max_workers=10) as pool:
        active=[pool.submit(fetch,i,pos,resolved[i]) for i,pos in jobs]
        for i,job in enumerate(as_completed(active),1):
            job.result()
            if i%40==0:print(i,'/',len(jobs),flush=True)
    dest=ROOT/'build'/'phase1-all-distances.nibble';tmp=dest.with_suffix('.part');h=sha256()
    with tmp.open('wb') as out:
        for i,(size,expected) in enumerate(PARTS):
            p=sha256()
            for pos in range(0,size,CHUNK):
                data=(D/f'{i}-{pos:010d}').read_bytes();out.write(data);p.update(data);h.update(data)
            if p.hexdigest()!=expected:raise ValueError('release part digest mismatch')
    if h.hexdigest()!=TOTAL:raise ValueError('whole table digest mismatch')
    tmp.replace(dest);print(dest,h.hexdigest(),flush=True)

if __name__=='__main__':main()
