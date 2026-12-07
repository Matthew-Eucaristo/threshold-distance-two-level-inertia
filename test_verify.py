import unittest
import verify


class TestTwoLevelThresholdInertia(unittest.TestCase):
    def test_verify_all(self):
        verify.verify_all()

    def test_limiting_points_have_ip_one(self):
        for b in verify.MAXIMAL_BOXES_6:
            inert, _ = verify.reduced_pencil_inertia(*b)
            self.assertEqual(inert[0], 1)

    def test_minimal_signatures_have_ip_two(self):
        for m in verify.MINIMAL_15:
            inert, _ = verify.reduced_pencil_inertia(*m)
            self.assertEqual(inert, (2, 0, 2))


if __name__ == "__main__":
    unittest.main()
