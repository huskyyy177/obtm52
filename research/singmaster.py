"""Map a Singmaster cubie listing to the fixed-frame virtual facelet model."""
from . import interface as q

FACES = 'URFDLB'
ORDER = 'UF UR UB UL DF DR DB DL FR FL BR BL UFR URB UBL ULF DRF DFL DLB DBR'.split()

def cubie(text):
    p=tuple(3*sum(q.NORMAL[FACES.index(f)][i] for f in text) for i in range(3))
    return [q.KEYLIST.index((p,q.NORMAL[FACES.index(f)])) for f in text]

SLOTS = [cubie(s) for s in ORDER]

def facelets(text):
    pieces=text.removeprefix('SING ').split()
    q.require(len(pieces)==20 and all(set(p) in [set(f) for f in ORDER] and len(p)==len(s)
                                    for p,s in zip(pieces,ORDER)),'Singmaster piece list')
    result=bytearray(range(54))
    for slots,piece in zip(SLOTS,pieces):
        for slot,src in zip(slots,cubie(piece)):result[slot]=src
    q.require(sorted(result)==list(range(54)),'duplicate Singmaster piece')
    return bytes(result)

def listing(permutation):
    return 'SING '+' '.join(''.join(FACES[q.NORMAL.index(q.KEYLIST[permutation[i]][1])] for i in slots) for slots in SLOTS)
