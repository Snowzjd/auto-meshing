import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"auto-meshing/scripts"))
import unittest

from verify_native_affine_lineage import _verify_face_owners


class FinalFaceOwnersTest(unittest.TestCase):
    # A lateral quad, an inter-layer triangle, and a base wall triangle.
    keys = ((1, 2, 3, 4), (2, 3, 4), (1, 5, 6))

    def check_faces(self, final_keys, a, b):
        _verify_face_owners({0, 1, 2}, {2}, self.keys.__getitem__,
                            [0, 1, 0], [1, 2, -1], {0: 11, 1: 12, 2: 13},
                            final_keys, a, b)

    def test_exact_owner_pairs_allow_reversed_interior_order(self):
        self.check_faces(self.keys, [12, 13, 11], [11, 12, 0])

    def test_duplicate_same_node_face_ids(self):
        # Each wedge sees the right node set, but on a different final face ID.
        with self.assertRaisesRegex(ValueError, "Missing or duplicate final face for source face 1$"):
            self.check_faces(self.keys + (self.keys[0],), [11, 12, 11, 12], [0, 13, 0, 0])

    def test_wrong_second_owner(self):
        # The second owner is a matched wedge, but not the one across this face.
        with self.assertRaisesRegex(ValueError, "Final face owner mismatch for source face 1$"):
            self.check_faces(self.keys, [11, 12, 11], [13, 13, 0])

    def test_wrong_base_wall_owner(self):
        with self.assertRaisesRegex(ValueError, "Final face owner mismatch for source face 3$"):
            self.check_faces(self.keys, [11, 12, 12], [12, 13, 0])


if __name__ == "__main__":
    unittest.main()
