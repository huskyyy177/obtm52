"""Build an edge-pattern heuristic for positive stage-3 word search on a CUDA GPU.
Only replays of the words enter the proof. Cache is optional for verification.
"""
from run import BUILD
from research.junction import NE, NC

KERNEL = r'''
__constant__ unsigned char A[240],B[240];
__device__ __forceinline__ unsigned rank_child(const unsigned char *p,int m){
    unsigned mask=4095,r=0;
    #pragma unroll
    for(int i=0;i<10;++i){unsigned v=B[12*m+p[A[12*m+i]]];r=r*(12-i)+__popc(mask&((1u<<v)-1));mask^=1u<<v;}
    return r;
}
extern "C" __global__ void level(const unsigned char *prior,unsigned char *dist,int depth,const unsigned char* select,const unsigned* weights,unsigned first,unsigned last,int top){
    unsigned r=first+blockDim.x*blockIdx.x+threadIdx.x;if(r>=last)return;
    if(top ? prior[r]!=depth : prior[r]!=255)return;
    unsigned char p[12];unsigned unused=4095,rest=r,s=0;
    #pragma unroll
    for(int i=0;i<10;++i){unsigned v=rest/weights[i];rest-=v*weights[i];s^=v;unsigned x=select[12*unused+v];p[i]=x;unused^=1u<<x;}
    p[10]=select[12*unused+(s&1)];p[11]=select[12*unused+1-(s&1)];
    for(int m=0;m<20;++m){unsigned y=rank_child(p,m);
        if(top){if(prior[y]==255){unsigned *word=((unsigned*)dist)+(y>>2);unsigned shift=8*(y&3),mask=255u<<shift;
            unsigned seen=atomicCAS(word,0,0);while(((seen>>shift)&255u)==255u){unsigned old=atomicCAS(word,seen,(seen&~mask)|((depth+1u)<<shift));if(old==seen)break;seen=old;}}}
        else if(prior[y]==depth){dist[r]=depth+1;return;}}
}
'''

def build(path):
    import math, numpy as np, cupy as cp
    from research.junction import write_tables
    table=BUILD/'junction_moves.bin'
    if not table.exists():write_tables(table)
    data=table.read_bytes();size=24+2*NC;assert len(data)==20*size
    s=cp.RawModule(code=KERNEL,options=('-std=c++17',));kernel=s.get_function('level')
    for name,off in [('A',0),('B',12)]:
        b=np.frombuffer(b''.join(data[m*size+off:m*size+off+12] for m in range(20)),dtype='u1');ptr=s.get_global(name);ptr.copy_from_host(b.ctypes.data,b.size)
    select=np.zeros((4096,12),'u1');
    for mask in range(1,4096):
        idx=[i for i in range(12) if mask>>i&1]; select[mask,:len(idx)]=idx
    sel=cp.asarray(select);wt=cp.asarray([math.factorial(11-i)//2 for i in range(10)],dtype='u4');dist=cp.full(NE,255,dtype='u1');dist[0]=0;depth=0;front=1;total=1
    while total<NE:
        nxt=dist.copy()
        for lo in range(0,NE,1<<21):
            hi=min(NE,lo+(1<<21));kernel(((hi-lo+255)//256,),(256,),(dist,nxt,np.int32(depth),sel,wt,np.uint32(lo),np.uint32(hi),np.int32(front*8<NE-total)))
        dist=nxt;depth+=1;front=int(cp.count_nonzero(dist==depth));total+=front;print('edge depth',depth,front,total,flush=True)
        if not front:raise ValueError('edge pattern disconnected')
    dist.get().tofile(path)

if __name__=='__main__':build(BUILD/'stage3-edge.u8')
