"""Size of the entire fixed-frame domain enabling a non-stage quarter-turn return."""
from math import factorial
from . import junction as j, phase2 as p


def global_quarter_domain():
    j.entry_tables()
    seams = {}
    for move in (3,5,12,14):
        wings = p.WP[move]
        from_a = {i for i,slot in enumerate(j.FEM) if wings[slot]>=12}
        from_b = {i for i,slot in enumerate(j.FEM) if wings[slot+12]<12}
        p.require(from_a==from_b and len(from_a)==4,'quarter-turn seam')
        seams[move] = from_a
        centers = p.CP[move]
        for rank in j.RL:
            mask = j.MASKS[rank]
            moved = p.perm_mask(mask,[x%8 for x in centers[16:]])
            p.require((j.MASKS.index(moved) in j.RL)==(rank in (0,69)), 'centre test')
    p.require(seams[3]==seams[5] and seams[12]==seams[14] and seams[3].isdisjoint(seams[12]), 'opposite faces')
    p.require(all(p.TOGGLE[m]==1 for m in range(18,36) if m%3!=1),'wide quarter parity')
    centers = 35*35*2*2
    each = centers * (factorial(4)*factorial(8)//2)
    both = centers * (factorial(4)**3//2)
    return {'fixed_frame_total_raw_coordinates':j.NE*j.NC,'qualifying_centres':centers,
            'right_or_left_individually':each,'both_faces':both,'either_face':2*each-both,
            'other_coordinates':j.NE*j.NC-(2*each-both)}
