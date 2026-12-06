import unittest

from research.entrance_inventory import transport
from research.phase2 import WP
from research.return_geometry import symmetries


class MissedMatchingFrames(unittest.TestCase):
    def test_move_then_spatial_frame_matchings(self):
        # A descending edge stores the pullback of the child's representative.
        for transform in symmetries()[::7]:
            frame = [transform[1](1 << j).bit_length() - 1 for j in range(24)]
            for m in (0, 13, 19, 27, 35):
                push = [frame[WP[m][j]] for j in range(24)]
                back = [push.index(j) for j in range(24)]
                for rank in (0, 37, 315542677992, 316234143224):
                    moved = transport(transport(rank, WP[m]), frame)
                    self.assertEqual(moved, transport(rank, push))
                    self.assertEqual(transport(moved, back), rank)
