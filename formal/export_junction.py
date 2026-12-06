"""Generate independently decidable Lean statements from the small word certificate."""
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from junction import CERT, verify_identity
from research.interface import parse
from run import read_json


def render(rows):
    lines=['import JunctionGeometry','','namespace Junction','open CubeGeometry','']
    names=[]
    for i,r in enumerate(rows):
        w=f'w{i:02}'; names.append(w)
        lists=[str(list(parse(r[k]))) for k in ('anchor','rewind','solution','outer_effect')]
        lists.extend((str(r['rotation']),str(r['prefix_cost']),str(verify_identity(r))))
        lines += [f'-- {r["id"]}  (edge, centre) = {tuple(r["coord"])}',f'def {w} : Witness := ⟨'+', '.join(lists)+'⟩',
                  'set_option maxRecDepth 30000 in','set_option maxHeartbeats 8000000 in',f'theorem {w}_ok : valid {w} = true := by decide','']
    lines += ['def catalogue : List Witness := ['+', '.join(names)+']','',
              'theorem catalogue_valid {r : Witness} (hr : r ∈ catalogue) : valid r = true := by',
              '  simp only [catalogue, List.mem_cons] at hr',
              '  rcases hr with '+' | '.join(['rfl']*len(names)+['h'])]
    lines += [f'  · exact {w}_ok' for w in names]
    lines+=['  · cases h','','theorem catalogue_lift {r : Witness} (hr : r ∈ catalogue) {P : Type}',
            '    (palette : Sticker → P) {s : Sticker} (hs : s ∈ stickers) :',
            '    palette (lhs r s) = palette (rhs r s) := lift (catalogue_valid hr) palette hs','','end Junction','']
    return '\n'.join(lines)

if __name__=='__main__':
    (ROOT/'formal/JunctionCertificates.lean').write_text(render(read_json(CERT)['identities']),encoding='utf8',newline='\n')
