"""Complete the small residual list of a translated-ball bitmap by physical paths.

Any returned solution is verified on 96 ordinary 4x4 stickers. Symmetry is a
conjugation of the whole proof. The opposite wide half-turn differs by a free
proper rotation, which must be commuted through the proposed solving word.
"""
import re
import subprocess
from boundary import inverse_perm
from boundary_fibres import CACHE, prepare_two_phase
from hard_depth20 import decoded, symmetries
from research import interface as q
from research.singmaster import facelets, listing
from run import BUILD, read_json, write_json

def maps():
    mirror=bytes(q.INDEX[((-x,y,z),(-u,v,w))] for (x,y,z),(u,v,w) in q.STICKERS)
    frames=(*q.FRAMES,*(q.apply(r,mirror) for r in q.FRAMES)); group=[]
    for r,mp in zip(frames,symmetries()):
        if mp[q.WIDE2] not in (19,28):continue
        t=bytes(q.apply(q.SYMBOLS,r)[bl[0]] for bl in q.BLOCKS)
        f=next(f for f in q.FRAMES if q.apply(q.P[19],f)==q.P[mp[19]])
        fi=inverse_perm(f);conj={p:m for m,p in enumerate(q.P)}
        # From z' W to z' W' use f. Slide this f past the solution and omit
        # the final zero-cost frame. Reflection is never executed as a move.
        moves=tuple(conj[q.apply(q.apply(f,q.P[m]),fi)] for m in mp)
        group.append((t,inverse_perm(t),mp,moves))
    return group

def classes(lines):
    states={facelets(s):s for s in lines}; q.require(len(states)==len(lines),'duplicate holes')
    group=maps();seen=set();result=[]
    for state,text in sorted(states.items()):
        if state in seen:continue
        orbit={}
        for i,(g,gi,_,_) in enumerate(group):
            img=q.apply(q.apply(gi,state),g)
            if img in states:orbit.setdefault(states[img],i);seen.add(img)
        result.append((text,orbit))
    return result

def replay(text,u,v,budget):
    z=q.act(q.FACE,u);q.require(q.normalize(q.act(q.SYMBOLS,u))==facelets(text) and
        len(v)<=budget and any(q.apply(q.act(z,(19,)+v),f)==q.FACE for f in q.FRAMES),'physical lift replay')

def spread(text,orbit,u,v,budget):
    group=maps();rows=[]
    for st,i in orbit.items():
        _,_,mp,moves=group[i];uu=tuple(mp[m] for m in u);vv=tuple(moves[m] for m in v)
        replay(st,uu,vv,budget);rows.append({'z':st,'outer_setup':q.spell(uu),'solution':q.spell(vv)})
    return rows

def two_phase(texts,target,probes,threads):
    if not texts:return []
    p=subprocess.run([prepare_two_phase(),'-t',str(threads),'-M',str(probes),'-s',str(target)],cwd=CACHE,
                     input='\n'.join(texts)+'\n',capture_output=True,text=True,check=True)
    hits=[decoded(w.encode()) for w in re.findall(r'Solution \d+ len \d+ probes \d+\n([A-Z123]+)',p.stdout)]
    q.require(len(hits)==len(texts),'missing solver answers');return hits

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('list');p.add_argument('--threads',type=int,default=12)
    p.add_argument('--probes',type=int,nargs='+',default=[1000,40000,1200000]);p.add_argument('--tag',default='sf-direct')
    a=p.parse_args(); lines=(CACHE/a.list).read_text('ascii').splitlines();orbits=dict(classes(lines));left=list(orbits)
    path=BUILD/(a.tag+'.json'); existing=read_json(path) if path.exists() else [];words={r['z']:r for r in existing};
    left=[s for s in left if s not in words];out=BUILD/(a.tag+'-setups.json');setups=read_json(out) if out.exists() else {}
    for probes in a.probes:
        if not left:break
        outputs=two_phase(left,19,probes,a.threads);rem=[]
        for s,w in zip(left,outputs):
            q.require(q.normalize(q.act(q.SYMBOLS,w))==facelets(s),'bad cube solver spelling')
            if s not in setups or len(w)<len(q.parse(setups[s])):setups[s]=q.spell(w)
            if len(w)<=19:
                v=(19,)+q.inverse(w);replay(s,w,v,20);words[s]={'z':s,'outer_setup':q.spell(w),'solution':q.spell(v)}
            else:rem.append(s)
        left=rem;write_json(out,setups);write_json(path,list(words.values()));print(probes,'open reps',len(left),'open positions',sum(len(orbits[s]) for s in left),flush=True)
