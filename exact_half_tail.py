"""Discharge the remaining depth-12 HTM questions by exhaustive 6+6 search."""
import argparse
import gzip
import subprocess

from boundary import inverse_perm
from half_tail import CERT,build_group,check_cert
from research import interface as q
from run import BUILD,ROOT,binary,write_json


def experiment():
    states,idx,dist,neighbours=build_group()
    lab=check_cert(gzip.decompress(CERT.read_bytes()),idx,dist,neighbours)
    tail={h for h,j in idx.items() if lab[j]>12}
    rot=[bytes(q.apply(q.SYMBOLS,r)[b[0]] for b in q.BLOCKS) for r in q.FRAMES]
    acts=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    orbits={}
    for h in sorted(tail):
        images={q.apply(q.apply(inverse_perm(r),g),r) for r in rot for g in (h,inverse_perm(h))}
        q.require(images<=tail,'incomplete rotation/inversion closure')
        orbits[min(images)]=images
    q.require(sum(map(len,orbits.values()))==len(tail),'overlapping orbits')
    reps=sorted(orbits); lines=[' '.join(map(str,r)) for r in acts]+[str(len(reps))]+[' '.join(map(str,h)) for h in reps]
    p=subprocess.run([binary('outer_twelve')],input='\n'.join(lines),text=True,capture_output=True,check=True)
    entries=[]; solved=0; rejected=0; words={}
    for h,line in zip(reps,p.stdout.splitlines(),strict=True):
        no,size,walks,status,*t=line.split();q.require(int(no)==len(entries) and int(size)==8240087,'B6 input')
        w=tuple(map(int,t)); orbit=orbits[h]
        if status=='HIT':
            q.require(0<len(w)<=12 and all(m<18 for m in w) and q.normalize(q.act(q.SYMBOLS,w))==h,'invalid HTM witness')
            for r in rot:
                mp=[acts.index(q.apply(q.apply(inverse_perm(r),a),r)) for a in acts]
                for v in (w,q.inverse(w)):
                    t=tuple(mp[m] for m in v);key=q.normalize(q.act(q.SYMBOLS,t));q.require(key in orbit,'transport');words[key]=t
            solved+=len(orbit)
        else:
            q.require(status=='MISS' and not w,'invalid search record'); rejected+=len(orbit)
        entries.append({'facelet_permutation':list(h),'orbit_size':len(orbit),'outcome':status,
                        'face_word':q.spell(w) if w else None,'suffixes_checked':int(walks)})
    q.require(len(words)==solved and solved+rejected==len(tail),'transport count')
    return {'radius_six_ball':8240087,'half_group_states':len(states),'start_unproved_at_12':len(tail),
            'rotation_inverse_orbits':entries,'newly_solved_at_12':solved,
            'proved_htm_distance_exactly_13':rejected,'uniform_htm_upper':13 if rejected else 12,
            'global_four_cube_bound_proved':False}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--write-reference',action='store_true');a=ap.parse_args()
    r=experiment();write_json((ROOT/'results' if a.write_reference else BUILD)/'exact_half_tail.json',r)
    print('<=12:',r['newly_solved_at_12'],'exactly 13:',r['proved_htm_distance_exactly_13'])
