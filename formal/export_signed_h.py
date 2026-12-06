"""Generate a Lean check of signed-entry separation for the 264 H exceptions."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from run import ROOT
from signed_h import separation


def render():
    bad,half=separation(); probe=[0,11,1,3]
    tags=sorted({int.from_bytes(bytes(x[i] for i in probe),'big') for x in bad})
    fmt=lambda a: '#['+','.join(str(n) for n in a)+']'
    lines=['import CubeExceptions','import JointRoutes','','namespace SignedH','open CubeExceptions','',
           '/-- Four fixed facelets suffice to separate the listed sets. -/',
           'def tag (s : Array Nat) := ((s[0]! * 256 + s[11]!) * 256 + s[1]!) * 256 + s[3]!',
           'def tags : List Nat := '+str(tags),
           'def half : List (Array Nat) := [',',\n'.join('  '+fmt(h) for h in half)+']','',
           'def valid (s : Array Nat) := tags.contains (tag s) &&',
           '  half.all (fun t => !(tags.contains (tag (mul s t))))','']
    names=[]
    for i in range(0,len(bad),12):
        name=f'part{i//12:02}';names.append(name)
        lines += [f'def {name} : List (Array Nat) := [',',\n'.join('  '+fmt(x) for x in bad[i:i+12])+']',
                  'set_option maxHeartbeats 6000000 in','set_option maxRecDepth 18000 in',
                  f'theorem {name}_ok : {name}.all valid = true := by decide','']
    lines += ['def exceptions := '+' ++ '.join(names),'', 'theorem checked : exceptions.all valid = true := by',
              '  simp only [exceptions, JointRoutes.all_app, '+', '.join(n+'_ok' for n in names)+', Bool.and_self]','',
              'theorem size : exceptions.length = 264 ∧ half.length = 4 := by decide','',
              'private theorem both {a b : Bool} (h : (a && b) = true) : a = true ∧ b = true := by',
              '  cases a <;> cases b <;> simp_all','',
              'theorem separated (h t : Array Nat) (hm : h ∈ exceptions) (tm : t ∈ half) :',
              '    mul h t ∉ exceptions := by',
              '  intro bad','  have h1 := List.all_eq_true.mp checked h hm',
              '  have h2 := List.all_eq_true.mp checked (mul h t) bad',
              '  unfold valid at h1 h2',
              '  have signed := List.all_eq_true.mp (both h1).2 t tm',
              '  have tagged := (both h2).1',
              '  simp [tagged] at signed','','end SignedH','']
    return '\n'.join(lines)

if __name__=='__main__':
    (ROOT/'formal/SignedH.lean').write_text(render(),encoding='utf8',newline='\n')
