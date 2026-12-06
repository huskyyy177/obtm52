"""Keep physical colour naming and the initial corner/wing label bit aligned across entrances."""
from itertools import permutations, product
from research import phase2 as p, junction as stage
from research.exception_stage import physical_components


def detail(case, split_b, split_d, rank, word):
    edge, halves, order, bit_change = physical_components(case, split_b, split_d, rank, word)
    result=[]
    for assignment in permutations(range(3)):
        frame=1^p.parity([assignment[axis] for axis in order])
        for swapped in product(range(2),repeat=3):
            u,f,r=[mask^(255*swapped[axis]) for mask,axis in zip(halves,order)]
            for bit in (0,1):
                centre=stage.center_rank(u,f,r^(255*frame),frame^1^bit_change^bit)
                result.append((edge,centre))
    return result
