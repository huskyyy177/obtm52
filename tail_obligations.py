"""Separate the uncovered reduction fibres by HTM distance of their actual residual."""

from fractions import Fraction

from prefix_ball import G4
from research.phase2 import require
from run import ROOT, read_json, write_json

OUTPUT = ROOT / "results/tail_obligations.json"


def derive(wave, sizes):
    cumulative = {
        r: Fraction(*wave["whole_cube"][str(r + 20)]["reduction_only_fraction"])
        for r in (29, 30, 31)
    }
    cumulative[32] = Fraction(1)
    group = sizes[20]
    result = {}
    for b in (49, 50, 51):
        layers = []
        for r in (29, 30, 31, 32):
            tail = b - r
            if tail >= 20:
                continue
            # The number in this one stratum is bounded by ALL fibres whose
            # best known uniform reduction cost exceeds r-1. These individual
            # ceilings are unnecessary for the joint bound, which is sharper.
            prev = cumulative.get(r - 1, Fraction(0))
            count = (1 - prev) * G4 * Fraction(group - sizes[tail], group)
            layers.append(
                {
                    "uniform_reduction_cost": r,
                    "unresolved_HTM_depths": list(range(tail + 1, 21)),
                    "starts_at_most": count.numerator // count.denominator,
                }
            )
        bound = Fraction(*wave["whole_cube"][str(b)]["fraction"])
        n = (bound.numerator * G4 + bound.denominator - 1) // bound.denominator
        result[str(b)] = {
            "whole_cube_unsolved_by_certificate_at_most": G4 - n,
            "cost_depth_obligations": layers,
        }
    return result


if __name__ == "__main__":
    import argparse

    from partition_cover import outer_ball_bounds

    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--write", action="store_true")
    opts = a.parse_args()
    data = derive(read_json(ROOT / "results/shorter_wave.json"), outer_ball_bounds())
    if opts.write:
        write_json(OUTPUT, data)
    require(data == read_json(OUTPUT), "outer residual obligations")
    for b, r in data.items():
        print(
            b,
            [
                (v["uniform_reduction_cost"], v["unresolved_HTM_depths"])
                for v in r["cost_depth_obligations"]
            ],
        )
