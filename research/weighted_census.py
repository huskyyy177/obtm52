"""Count exact axis unions for a physical full layout by multiplying its
three counts of unresolved internal splits, inside each fixed partition.
"""
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
import json,gzip,subprocess
from run import ROOT,BUILD,binary,read_json,write_json
from terminal_layers import CERT
from research.seed_wave import DIR
from entrance_shells import lines

def count_union(extra=None):
    import numpy as np
    w=read_json(DIR/'weighted.json');dat=json.loads(gzip.decompress(CERT.read_bytes()));source=DIR/'weighted-reach.u8';dest=DIR/('combined.u8' if extra is None else 'partition-combined.u8')
    with source.open('rb') as f:assert file_digest(f,'sha256').hexdigest()==w['byte_sha256']
    flags=np.memmap(dest,'u1',mode='w+',shape=(source.stat().st_size,));flags[:]=np.memmap(source,'u1',mode='r')
    for spec,rows in [('far12',dat['outer']),('hard11',dat['detour'])]:
        shorter={r[0] for name,table in dat['shorter'].items() if name.startswith(spec) and name.endswith('/15') for r in table if r[-1]<1024}
        for i,row in enumerate(rows):
            id=row[0];flags[id//2]|=np.uint8((3 if i in shorter else 1)<<(4*(id%2)))
    if extra is not None:
        for dense,budget in extra:
            mark=(1<<(17-budget))-1;flags[dense//2]|=np.uint8(mark<<(4*(dense%2)))
    flags.flush();del flags
    exe=binary('prefix_joint');base=read_json(ROOT/'results/prefix_joint.json');
    def one(bit):
        out=subprocess.check_output([exe,BUILD/'phase1-all-distances.nibble',dest,str(bit)],text=True);b=[int(l.split()[3]) for l in out.splitlines() if l.startswith('U ')];return b
    with ThreadPoolExecutor(2) as pool: bounds=list(pool.map(one,range(4)))
    ordinary=[r['centre_parity_remaining'] for r in base['best_of_three_axes']]+[0];allbins=[]
    for bit,tail in enumerate(bounds):
        tail.append(0);assert all(x<=y for x,y in zip(tail,ordinary));covered=[ordinary[i]-tail[i] for i in range(7)];layer=[covered[i]-covered[i+1] for i in range(6)];assert all(a>=0 for a in layer);allbins.append(layer)
    r={'budgets':[52,51,50,49],'min_depths':[7,8,9,10,11,12],'layouts_with_uniform_entry':allbins,'weighted':w};write_json(DIR/('census.json' if extra is None else 'partition-census.json'),r);print(allbins,flush=True);return r
if __name__=='__main__':count_union()
