from hashlib import file_digest
from math import comb
from pathlib import Path
import subprocess,os
from research.seed_wave import sources,DIR,BUILD,ROOT,LOGICAL,TOTAL
from research.return_geometry import sphere_reps
from entrance_shells import lines,emit
from run import write_json,read_json

KERNEL=r'''
extern "C" __global__ void grow(const DeviceBlock* blocks,const uint64_t* offsets,const uint64_t* words,const uint32_t* prefix,const uint16_t* ab,const uint8_t* ac,const DeviceTransition* trans,const uint8_t* prior,uint8_t* next,const uint8_t* ds,uint64_t first,uint64_t end,int wave,unsigned* errors,int seedRadius){
    uint64_t i=first+blockDim.x*blockIdx.x+threadIdx.x;if(i>=end)return;
    unsigned old=prior[i],d=ds[i],wanted=0;
    // No seed can reach a centre vertex farther than seedRadius + wave.
    for(unsigned p=0;p<2;++p){unsigned depth=(d>>(4*p))&15;
        for(unsigned b=0;b<4;++b)if(depth<=seedRadius+wave)wanted|=1u<<(4*p+b);}
    wanted&=~old;unsigned out=old;
    if(wanted){DeviceIndexView idx{blocks,offsets,words,prefix,ab,ac,trans};uint16_t block;uint32_t q;bool valid=true;device_decode_center(idx,i,&block,&q,&valid);
        for(int m=0;m<36&&(out&wanted)!=wanted;++m){uint64_t y;uint8_t t;device_child_center(idx,block,q,m,&y,&t,&valid);if(!valid){atomicAdd(errors,1);return;}
            unsigned x=prior[y];if(t)x=((x>>4)|(x<<4))&255;out|=x&wanted;}}
    next[i]=out;
}'''

def run(extra_level8=(), work=None, extra_four=(), reduction_three=()):
    import cupy as cp,numpy as np
    work=DIR if work is None else work
    work.mkdir(parents=True,exist_ok=True)
    host,dev=sources();layers=sphere_reps(4 if extra_four else 3);
    import json,gzip
    lists=json.loads(gzip.decompress((ROOT/'certificates/entrance_shells.json.gz').read_bytes()))['families'];seeds=[[] for _ in range(4)]
    for k in range(1,4):seeds[k-1]=[layers[k][i] for i,_,n,*r in lists[k-1] if n==0]
    seeds[0].extend(layers[0]);seeds[1].extend(layers[3][i] for i in sorted({0,1,*extra_level8}));
    if reduction_three:seeds[1].extend(layers[3][i] for i in sorted(set(reduction_three)-{0,1,*extra_level8}))
    if extra_four:seeds[2].extend(layers[4][i] for i in sorted(set(extra_four)))
    # Bucket i pays at most 23+i turns to reduction. An ordinary seed takes
    # 7+i turns to entry and at most 16 more to reduce. Mixed third-shell
    # seeds in bucket 1 instead certify 9+15. The four propagated bits have
    # reduction budgets 32, 31, 30 and 29, including those mixed cases.
    allrows=[(level,seed) for level,group in enumerate(seeds) for seed in group];emit(work/'weighted-seeds.txt',(s for _,s in allrows));(work/'index.cpp').write_text(host,encoding='ascii',errors='replace');exe=work/('index.exe' if os.name=='nt' else 'index');subprocess.run([os.environ.get('CXX','g++'),'-std=c++20','-O3',work/'index.cpp','-o',exe],check=True);subprocess.run([exe],cwd=work,check=True)
    with (work/'index-logical.bin').open('rb') as f:assert file_digest(f,'sha256').hexdigest()==LOGICAL
    ids=[int(s) for s in (work/'weighted-ids.txt').read_text().splitlines()];assert len(ids)==len(allrows);dsfile=BUILD/'phase1-all-distances.nibble';
    with dsfile.open('rb') as f:assert file_digest(f,'sha256').hexdigest()==TOTAL
    disk=np.memmap(dsfile,dtype='u1',offset=208,mode='r');ds=cp.asarray(disk);N=len(disk);prev=cp.zeros(N,'u1');nxt=cp.empty_like(prev)
    arrays=[cp.asarray(np.fromfile(work/f,'u1')) for f in ('blocks','offsets','words','prefix','ab','ac','trans')];mod=cp.RawModule(code=dev+KERNEL,options=('-std=c++17',));kernel=mod.get_function('grow');choose=np.array([[comb(n,k) if k<=n else 0 for k in range(25)] for n in range(25)],dtype='u4');mod.get_global('d_choose').copy_from_host(choose.ctypes.data,choose.nbytes)
    err=cp.zeros(1,'u4');stride=1<<22;hist=[]
    # Arrivals are timed so every bit is read after exactly its available
    # radius. Inject before or after the designated iteration accordingly.
    for t in range(10):
        for id,(level,seed) in zip(ids,allrows):
            for b in range(4):
                if t==level+b:prev[id//2]|=np.uint8(1<<(4*(id%2)+b))
        if t==9:break
        for first in range(0,N,stride):
            end=min(first+stride,N);kernel(((end-first+255)//256,),(256,),(*arrays,prev,nxt,ds,np.uint64(first),np.uint64(end),np.int32(t+1),err,np.int32(4 if extra_four else 3)))
        cp.cuda.Stream.null.synchronize();assert int(err[0])==0;prev,nxt=nxt,prev;print('weighted centre ball',t+1,flush=True)
    dest=work/'weighted-reach.u8'; hostbits=prev.get();hostbits.tofile(dest)
    for d in range(13):
        count=[0]*4
        for lo in range(0,N,1<<23):
            q=disk[lo:lo+(1<<23)];r=hostbits[lo:lo+(1<<23)]
            for p in range(2):
                subset=r[((q>>(4*p))&15)==d]>>(4*p)
                for b in range(4):count[b]+=int(np.count_nonzero(subset&(1<<b)))
        hist.append([d,*count]);print('exact',hist[-1],flush=True)
    with dest.open('rb') as f:h=file_digest(f,'sha256').hexdigest()
    write_json(work/'weighted.json',{'seeds_by_uniform_entry_cost':{str(i+7):len(group) for i,group in enumerate(seeds) if group},'counts_in_order_16_15_14_13':hist,'byte_sha256':h})

if __name__=='__main__':run()
