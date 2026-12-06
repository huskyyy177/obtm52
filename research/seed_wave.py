"""Reachability from the two uniformly solved three-sphere seeds in the full
6,902,491,710-vertex centre quotient. The upstream pinned independent index
is used for geometry. A parent is accepted only from the previous distance.
"""
from hashlib import file_digest,sha256
import math,subprocess,os,sys
from pathlib import Path
from urllib.request import urlopen
from run import BUILD,ROOT,write_json
from research.fetch_phase1 import TOTAL
from research.return_geometry import sphere_reps
from entrance_shells import emit,lines

UPSTREAM='https://raw.githubusercontent.com/AnanasClassic/4x4x4-obtm-54-research/41a96fab5124ff66ad1d1c800e11fcd2d322b424/research/phase1/independent_phase1_distance_checker_v1.cu'
SRC_HASH='6e23e149778ef9b5556f376f11ef4dabbd3ab4d769297f36f00f3b9ea2015407'
LOGICAL='f7cb62e04346625cbcc3cc3595b7703059c6cf16594a0ed4c582e04efffe99ea'
DIR=BUILD/'seed-wave'


def sources():
    f=BUILD/'phase1-independent.cu'
    if not f.exists():f.write_bytes(urlopen(UPSTREAM,timeout=35).read())
    p=f.read_bytes();assert sha256(p).hexdigest()==SRC_HASH;s=p.decode();DIR.mkdir(exist_ok=True)
    def part(a,b):return s[s.index(a):s.index(b,s.index(a)+len(a))]
    host=part('#include <algorithm>','#include <sys/mman.h>')+part('namespace independent_v1','void cuda_check(')+part('using Permutation','class LogicalSha256')
    host+='''class LogicalSha256 {std::ofstream out{"index-logical.bin",std::ios::binary};public:
    void update(const void* p,size_t n){out.write(static_cast<const char*>(p),n);}
    '''+part('  template <class T>\n  void scalar','  std::string finish()')+''' std::string finish(){out.close();return "see SHA256 of index-logical.bin";}};
    '''+part('struct DecodedDense','constexpr uint64_t kPayloadBytes').replace(' private:',' public:')
    host+='''}\nusing namespace independent_v1;
    template<class C> void save(const char* file,const C& c){std::ofstream f(file,std::ios::binary);f.write((const char*)c.data(),c.size()*sizeof(c[0]));require(bool(f),"dump failed");}
    int main(){IndependentDenseIndex idx(12,2000);save("blocks",idx.blocks());save("offsets",idx.offsets());save("words",idx.representative_words());save("prefix",idx.representative_prefix());save("ab",idx.action_b());save("ac",idx.action_c());save("trans",idx.transitions());
        for(auto name:{std::string("seed-centres"),std::string("weighted-seeds")}){std::ifstream in(name+".txt");if(!in)continue;std::ofstream f(name=="seed-centres"?"ids.txt":"weighted-ids.txt");RawState x{};unsigned par;while(in>>x.a>>x.b>>x.c>>par){x.parity=par;f<<idx.dense_identifier(x)<<'\\n';}require(in.eof()&&f,"seeds");}}
    '''
    defs=part('struct DeviceBlock','class LogicalSha256').replace('std::numeric_limits<uint32_t>::max()','0xffffffffu')
    dev='typedef unsigned long long uint64_t;typedef unsigned int uint32_t;typedef unsigned short uint16_t;typedef unsigned char uint8_t;\n'
    dev+=part('constexpr int kPositions','constexpr int kCudaThreads')+defs+part('__constant__ uint32_t d_choose','struct DeviceCounters')+part('__device__ __forceinline__ uint32_t device_relative_unrank','__device__ __forceinline__ unsigned long long warp_sum_u64')
    dev+='''extern "C" __global__ void expand(const DeviceBlock* blocks,const uint64_t* offsets,const uint64_t* words,const uint32_t* prefix,const uint16_t* ab,const uint8_t* ac,const DeviceTransition* trans,const uint8_t* ds,const uint8_t* prior,uint8_t* reach,uint64_t first,uint64_t end,int depth,unsigned* counts,unsigned* raw,unsigned* errors){
        uint64_t i=first+blockDim.x*blockIdx.x+threadIdx.x;if(i>=end)return;reach[i]=prior[i];
        unsigned d=ds[i],wanted=((d&15)==depth)|(((d>>4)==depth)<<1);if(!wanted)return;
        DeviceIndexView idx{blocks,offsets,words,prefix,ab,ac,trans};uint16_t block;uint32_t q;bool valid=true;device_decode_center(idx,i,&block,&q,&valid);unsigned found=0;
        for(int m=0;m<36&&found!=wanted;++m){uint64_t y;uint8_t t;device_child_center(idx,block,q,m,&y,&t,&valid);if(!valid){atomicAdd(errors,1);return;}unsigned prev=prior[y],cost=ds[y];
            if((wanted&1)&&((cost>>(4*t)&15)==depth-1)&&(prev&(1u<<t)))found|=1;
            if((wanted&2)&&((cost>>(4*(t^1))&15)==depth-1)&&(prev&(1u<<(t^1))))found|=2;}
        if(found){reach[i]=prior[i]|found;unsigned n=__popc(found);atomicAdd(counts+blockIdx.x,n);unsigned w=device_full_orbit_weight(idx,block,q,&valid);atomicAdd(raw+blockIdx.x,n*w);}
        if(!valid)atomicAdd(errors,1);
    }'''
    return host,dev


def propagate():
    import cupy as cp,numpy as np
    host,dev=sources();sf=DIR/'index.cpp';sf.write_text(host,encoding='ascii',errors='replace');exe=DIR/('index.exe' if os.name=='nt' else 'index');seeds=sphere_reps(3)[3][:2];emit(DIR/'seed-centres.txt',seeds)
    subprocess.run([os.environ.get('CXX','g++'),'-std=c++20','-O3',sf,'-o',exe],check=True);subprocess.run([exe],cwd=DIR,check=True)
    with (DIR/'index-logical.bin').open('rb') as f:assert file_digest(f,'sha256').hexdigest()==LOGICAL
    src=BUILD/'phase1-all-distances.nibble'
    with src.open('rb') as f:assert file_digest(f,'sha256').hexdigest()==TOTAL
    payload=np.memmap(src,dtype='u1',offset=208,mode='r');ds=cp.asarray(payload);bits=cp.zeros(len(ds),'u1');next_bits=cp.empty_like(bits);ids=[int(s) for s in (DIR/'ids.txt').read_text().splitlines()];assert len(ids)==2
    for k in ids:assert ((int(ds[k//2])>>(4*(k%2)))&15)==3;bits[k//2]|=np.uint8(1<<(k%2))
    arrays=[cp.asarray(np.fromfile(DIR/f,'u1')) for f in ('blocks','offsets','words','prefix','ab','ac','trans')];mod=cp.RawModule(code=dev,options=('-std=c++17',));kernel=mod.get_function('expand');choose=np.array([[math.comb(n,k) if k<=n else 0 for k in range(25)] for n in range(25)],dtype='u4');mod.get_global('d_choose').copy_from_host(choose.ctypes.data,choose.nbytes)
    rows=[];stride=1<<22;blocks=stride//256;co=cp.zeros(blocks,'u4');rw=cp.zeros(blocks,'u4');errors=cp.zeros(1,'u4')
    for depth in range(4,13):
        co.fill(0);rw.fill(0)
        for start in range(0,len(ds),stride):
            hi=min(start+stride,len(ds));kernel(((hi-start+255)//256,),(256,),(*arrays,ds,bits,next_bits,np.uint64(start),np.uint64(hi),np.int32(depth),co,rw,errors))
        assert int(errors[0])==0;bits,next_bits=next_bits,bits;row=[depth,int(co.sum(dtype='u8')),int(rw.sum(dtype='u8'))];rows.append(row);print('wave',*row,flush=True);write_json(DIR/'progress.json',rows)
    dest=DIR/'reached.u8';bits.get().tofile(dest);return rows

if __name__=='__main__':propagate()
