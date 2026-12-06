import argparse, subprocess
from research import phase2 as p
from research.replay import deposit
from research.return_geometry import symmetries
from research.seed_wave import DIR
from entrance_shells import lines,emit
from run import BUILD,ROOT,binary,read_json,write_json

D=BUILD/'hard-partition';R=ROOT/'results/hard_partition.json'

def prepare(workers):
    from terminal_layers import GEO,WORK,compute_cover
    D.mkdir(exist_ok=True);table=BUILD/'phase1-all-distances.nibble';part=DIR/'largest-partition.txt'
    with part.open('w') as f:subprocess.run([binary('prefix_joint'),table,DIR/'combined.u8','0'],check=True,stdout=f)
    subprocess.run([binary('partition_rows'),table,DIR/'combined.u8',part,D/'dense.txt'],check=True)
    rows=lines(D/'dense.txt')
    for budget,cap,support,group,where in [(16,5000,3,rows,'score16'),(15,65000,3,rows,'score15'),(14,500000,4,rows[:35],'axis14-strong')]:
        cases=D/f'{where}-cases.txt';words=D/f'words{cap}';emit(cases,(r[:5] for r in group));subprocess.run([binary('phase1_routes'),table,GEO,cases,words,str(cap),'2',str(workers),WORK/'raw3.txt','3'],check=True);compute_cover(cases,words,budget,support,D/f'{where}.txt',workers)


def ingest():
    from research.weighted_census import count_union
    rows=lines(D/'dense.txt');labels=[(row[-1],14 if i<35 else 15) for i,row in enumerate(rows)]
    output=count_union(labels);maximum=[s for s in (DIR/'largest-partition.txt').read_text().splitlines() if s.startswith('H ')];p.require(len(maximum)==1,'missing maximum')
    _,size,frequency,*key=maximum[0].split();return {'partition':[int(t) for t in key], 'uncertified_layouts_before':int(size),'partition_parity_keys_attaining_maximum':int(frequency),'dense_rows':rows,'rows_by_budget':{'16':sorted(lines(D/'score16.txt')),'15':sorted(lines(D/'score15.txt')),'14':sorted(lines(D/'axis14-strong.txt'))},'layouts_with_uniform_entry':output['layouts_with_uniform_entry']}


def audit(r=None):
    if r is None:r=read_json(R)
    a,b,c,sign=r['partition'];p.require(a|b|c==p.FULL and all(x.bit_count()==8 for x in (a,b,c)) and sign in (0,1),'invalid centre partition');axes=[a,b,c]
    p.require(r['uncertified_layouts_before']==35**3 and r['partition_parity_keys_attaining_maximum']>0,'incomplete original partition')
    rows=r['dense_rows'];p.require(len(rows)==105,'missing splits')
    for i,(j,A,B,C,sg,dense) in enumerate(rows):
        u=i//35;p.require(i==j and A==axes[u] and B==p.norm(axes[(u+1)%3],p.FULL^A) and C==deposit(p.SPLITS[i%35],A) and sign==sg==dense%2,'wrong physical projection')
    for budget,n in [(16,105),(15,105),(14,35)]:
        data=r['rows_by_budget'][str(budget)];p.require([row[0] for row in data]==list(range(n)) and all(w>0 and 0<=left<=raw<=1352078 and left<1024 for _,w,raw,left in data),'unsupported full matching claim')
    prev=read_json(ROOT/'results/seed_cover.json')['layouts_with_uniform_entry'];new=r['layouts_with_uniform_entry'];p.require(len(new)==4 and all(len(n)==6 and all(a<=b for a,b in zip(p0,n)) for p0,n in zip(prev,new)),'incorrect census refinement')
    sym=symmetries();orbit={tuple(sorted((action(a),action(b),action(c)))) for action,_ in sym}
    p.require(len(orbit)==48,'partition spatial degeneracy');delta=35**3*len(orbit)
    for i in range(4):
        for k in range(6):p.require(new[i][k]-prev[i][k]==(delta if i<3 and k==4 else 0),'new layouts overlap prior bound')
    return r

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--rebuild',action='store_true');a.add_argument('--publish',action='store_true');a.add_argument('--workers',type=int,default=12);o=a.parse_args()
    if o.rebuild:prepare(o.workers)
    if o.rebuild or o.publish:
        r=audit(ingest())
        if o.publish:write_json(R,r)
        else:p.require(r==read_json(R),'partition reconstruction differs')
    print(audit()['layouts_with_uniform_entry'])
