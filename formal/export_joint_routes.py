"""Export kernel-checkable physical actions, grouped in small independent batches."""
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from joint_routes import CERT, read_routes
from run import read_json


def render():
    cert=read_json(CERT); anchor,routes=read_routes(cert)
    names=[]; cert_lines=['import JointRoutes','','namespace JointRoutes','open CubeGeometry','',
                          'def anchor : List Nat := '+str(list(anchor)),'']
    for i in range(0,len(routes),4):
        name=f'batch{i//4:02}'; names.append(name)
        cert_lines.append('def '+name+' : List Route := [');words=[]
        for j,(w,t,_,_) in enumerate(routes[i:i+4],i):
            words.append('  ⟨'+', '.join((str(list(w)),str(list(t)),str(cert['routes'][j]['frame'])))+'⟩')
        cert_lines += [',\n'.join(words)+']','set_option maxRecDepth 40000 in',
                       'set_option maxHeartbeats 40000000 in',
                       'theorem '+name+'_ok : '+name+'.all (valid anchor) = true := by decide','']
    # Tiny wrapper, so editing the abstract proof does not recheck 117 physical words.
    cert_lines+=['end JointRoutes','']
    summary=['import JointRouteWords','','namespace JointRoutes','open CubeGeometry','',
             'def catalogue : List Route := '+ ' ++ '.join(names),'',
             'theorem catalogue_valid : catalogue.all (valid anchor) = true := by',
             '  simp only [catalogue, all_app, '+', '.join(n+'_ok' for n in names)+', Bool.and_self]','',
             'theorem every_lift (r : Route) (hr : r ∈ catalogue) {C : Type}',
             '    (paint : Sticker → C) {s : Sticker} (hs : s ∈ stickers) :',
             '    paint (startAction anchor r s) = paint (endAction r s) :=',
             '  forEveryResidual (List.all_eq_true.mp catalogue_valid r hr) paint hs','',
             'theorem route_count : catalogue.length = '+str(len(routes))+' := by decide','','end JointRoutes','']
    return '\n'.join(cert_lines), '\n'.join(summary)

if __name__=='__main__':
    for name,text in zip(('JointRouteWords.lean','JointRouteCertificates.lean'),render()):
        (ROOT/'formal'/name).write_text(text,encoding='utf8',newline='\n')
