"""Export six-turn template returns and the eight greatest eight-shell savings."""
import gzip
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import interface as q
from run import ROOT, read_json


def render():
    rows=[]
    def record(anchor, word, outside, frame):
        fields = (anchor,word,outside,frame)
        rows.append('  ⟨'+', '.join(str(list(x)) for x in fields)+'⟩')
    for word,group in read_json(ROOT/'certificates/shell_six.json').items():
        for r in group:
            record(q.inverse(q.parse(word)),q.parse(r['return']),q.parse(r['outer']),r['frame'])
    data=json.loads(gzip.decompress((ROOT/'certificates/shell_uniform.json.gz').read_bytes()))
    examples=[r for r in data['seeds'] if len(q.parse(r[2]))==3 and len(q.parse(r[1]))==8]
    q.require(len(examples)==8,'eight greatest savings')
    for _,a,w,i,f in examples: record(q.parse(a),q.parse(w),q.parse(data['outer'][i]),f)
    lines=['import JointRoutes','','namespace ShellReturns','open CubeGeometry Junction JointRoutes','',
           'structure Entry where','  anchor : List Nat','  path : List Nat','  outer : List Nat','  frame : List Nat','',
           'def route (e : Entry) : Route := ⟨e.path, e.outer, e.frame⟩','',
           'def valid (e : Entry) : Bool :=',
           '  ((e.anchor.length == 3 && e.path.length == 6) || (e.anchor.length == 8 && e.path.length == 3)) &&',
           '  e.anchor.all (stage.contains ·) && e.path.all (· < 36) && e.outer.all (· < 18) && e.frame.all (· < 2) &&',
           '  stickers.all (fun s => decide (startAction e.anchor (route e) s = endAction (route e) s))','']
    names=[]
    for i in range(0,len(rows),7):
        name=f'group{i//7:02}'; names.append(name)
        lines += [f'def {name} : List Entry := [',',\n'.join(rows[i:i+7])+']',
                  'set_option maxRecDepth 30000 in','set_option maxHeartbeats 30000000 in',
                  f'theorem {name}_checked : {name}.all valid = true := by decide','']
    lines += ['def catalogue := '+' ++ '.join(names),'','theorem checked : catalogue.all valid = true := by',
              '  simp only [catalogue, JointRoutes.all_app, '+', '.join(n+'_checked' for n in names)+', Bool.and_self]','',
              'theorem forEveryPalette {e : Entry} (member : e ∈ catalogue) {C : Type} (paint : Sticker → C)',
              '    {s : Sticker} (hs : s ∈ stickers) :',
              '    paint (startAction e.anchor (route e) s) = paint (endAction (route e) s) := by',
              '  have h := List.all_eq_true.mp checked e member',
              '  let eq := fun x => decide (startAction e.anchor (route e) x = endAction (route e) x)',
              '  have allEqual : stickers.all eq = true := by',
              '    unfold valid at h','    cases hEq : stickers.all eq with',
              '    | false => simp [eq] at hEq; simp [hEq] at h','    | true => rfl',
              '  exact congrArg paint (of_decide_eq_true (List.all_eq_true.mp allEqual s hs))','',
              'theorem count : catalogue.length = 147 := by decide','','end ShellReturns','']
    return '\n'.join(lines)


if __name__=='__main__':
    (ROOT/'formal/ShellReturns.lean').write_text(render(),encoding='utf8',newline='\n')
