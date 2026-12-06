"""Transport Byun's even six-step matching inventory between endpoint codes."""
from hashlib import sha256
from pathlib import Path
from subprocess import check_output
from zipfile import ZipFile
import gzip
import struct

from research import phase2 as p
from run import BUILD, binary

PREFIX = 'P1_53_OBTM_verification/'
PACKAGES = {
    '1_main': 'ac1e6db92c7c119808ca92e02ddedade1ea53a111e0246591ce4be776fa9e241',
    '2_bsets': '9d77d5da32d6387e14f0abb5c3e8d0cb91fbf5436c2f74ed5d0e903f27491809',
    '3_bv_out_a': '875a1a65f3f366d2549949f384e206eed1826d68ad0df584905cb00394951dd9',
    '4_bv_out_b': '037fc6653183b33a8ae388573e67a6596a50fb4d97b670f145cd95b332862cf5',
}
M = 316234143225


def read_package(name):
    file = BUILD / f'P1_53_OBTM_verification_{name}.zip'
    p.require(sha256(file.read_bytes()).hexdigest()==PACKAGES[name], 'archive SHA-256: '+name)
    return ZipFile(file)


def unrank(rank):
    p.require(0 <= rank < M, 'rank outside matching domain')
    digits=[]
    for base in range(1,24,2):
        rank, digit = divmod(rank,base)
        digits.append(digit)
    free=list(range(24));pairs=[]
    for digit in reversed(digits):
        x=free.pop(0);y=free.pop(digit);pairs.append((x,y))
    return pairs


def transport(rank, mapping):
    mate=[0]*24
    for x,y in unrank(rank):
        u,v=mapping[x],mapping[y];mate[u]=v;mate[v]=u
    free=list(range(24));result=0
    while free:
        x=free.pop(0);index=free.index(mate[x]);result=result*len(free)+index;free.pop(index)
    return result


def write_ranks(path, ranks):
    with path.open('wb') as f:
        for n in ranks:f.write(struct.pack('<Q',n))


def audit_inventory(work, full_cuts, standard_cuts):
    with read_package('1_main') as z:
        manifest={line.split()[1]:line.split()[0] for line in z.read(PREFIX+'SHA256SUMS.txt').decode().splitlines()}
    def member(z,name):
        data=z.read(name)
        p.require(sha256(data).hexdigest()==manifest[name.removeprefix(PREFIX)],'member digest: '+name)
        return data
    # Match every listed BAD rank to an independent exhaustive-run shard.
    # The external computation supplying the BAD lines is a named proof input.
    official={};maps=[]
    with read_package('2_bsets') as z:
        for code in p.CODES[:4]:
            data=member(z,PREFIX+f'bsets/B_{code}_0.u64'); raw=work/f'listed-{code}.u64';raw.write_bytes(data)
            ranks={r for r, in struct.iter_unpack('<Q',data)}
            p.require(len(ranks)*8==len(data) and max(ranks)<M, 'duplicate/out-of-range membership')
            official[code]=ranks
        for line in member(z,PREFIX+'bsets/maps.txt').decode().splitlines():
            dst,src,*mp=map(int,line.split());p.require(sorted(mp)==list(range(24)) and p.parity(mp)==0,'code symmetry')
            maps.append((dst,src,mp))
            official[dst]={transport(r,mp) for r in official[src]}
    sizes={c:len(s) for c,s in official.items()};shards=set();total=0
    for pack in ('3_bv_out_a','4_bv_out_b'):
        with read_package(pack) as z:
            for name in z.namelist():
                rows=gzip.decompress(member(z,name)).splitlines();tail=rows.pop().split();i,j=map(int,tail[1:3]);part=int(tail[4])
                p.require(tail[0]==b'COUNT' and 1<=i<=23 and 2<=j<=23 and j!=i and (i,j) not in shards and part==654729075,'shard coverage')
                shards.add((i,j));total+=part
                counts={(code,sign):0 for code in p.CODES for sign in (0,1)}
                for row in rows:
                    tag,rawc,raws,rawr=row.split();c,sg,r=map(int,(rawc,raws,rawr));p.require(tag==b'BAD','unknown enumeration record')
                    counts[c,sg]+=1
                    if sg==0:
                        p.require(r in official[c],'foreign or duplicate failure rank');official[c].remove(r)
                expected={f'{c}_{s}={n}'.encode() for (c,s),n in counts.items()}
                p.require(set(tail[5:])==expected,'shard tally')
    p.require(len(shards)==483 and total==M and not any(official.values()), 'missing pairing coverage')
    # Cross-check the published symmetry on the actual full-alphabet cuts,
    # not just on the two original code numbers.
    families={c:set() for c in p.CODES}
    for line in full_cuts.read_text().splitlines():
        i,h,d=map(int,line.split());families[p.CODES[i]].add(h)
    after={}
    for i,code in enumerate(p.CODES[:4]):
        dest=work/f'free-bad-{code}.u64'
        ans=list(map(int,check_output([binary('exception_returns'),str(i),standard_cuts,full_cuts,work/f'listed-{code}.u64',dest],text=True).split()))
        p.require(ans[:2]==[i,sizes[code]] and dest.stat().st_size==8*ans[2],'physical six-turn recheck');after[code]=ans[2]
    for dst,src,mp in maps:
        img=p.lookup(mp);p.require({p.norm(img(h)) for h in families[src]}==families[dst],'full-alphabet code transport')
        data=(work/f'free-bad-{src}.u64').read_bytes();write_ranks(work/f'free-bad-{dst}.u64',(transport(r,mp) for r, in struct.iter_unpack('<Q',data)));after[dst]=after[src]
    return {'shards':len(shards),'domain':total,'standard_misses_even':[sizes[c] for c in p.CODES],
            'full_alphabet_misses_even':[after[c] for c in p.CODES]}
