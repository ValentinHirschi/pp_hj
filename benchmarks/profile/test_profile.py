"""Unit tests of the profiling helpers (no pp_hj module needed): python3 -m unittest discover -s benchmarks/profile."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
import reduce as reducer  # noqa: E402
import stability  # noqa: E402


class ReduceTests(unittest.TestCase):
    def test_quantiles(self):
        q = common.quantiles([1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertEqual(q[0], 1.0)
        self.assertEqual(q[3], 3.0)
        self.assertEqual(q[-1], 5.0)
        self.assertIsNone(common.quantiles([]))

    def test_digit_classes(self):
        counts = reducer.digit_classes([0.0, 1e-16, 1e-7, 1e-2, None])
        self.assertEqual(sum(counts), 4)
        self.assertEqual(counts[-1], 2)  # 0 and 1e-16 are in the last class
        self.assertEqual(counts[0], 1)  # 2 digits: below 3
        self.assertEqual(counts[2], 1)  # 7 digits: 5 to 8

    def test_old_boson_masses(self):
        mw, mz = stability.old_boson_masses()
        self.assertAlmostEqual(float(mw), 80.38499404477372, places=9)
        ratio = (stability.higgs_mass("w") ** 2) / (mw * mw)
        self.assertAlmostEqual(float(ratio), 13074 / 5399, places=15)

    def test_exact_heft_symmetry(self):
        # |HEFT|^2 is symmetric under t <-> u
        mh2 = 125.0**2
        s, t = 1.0e6, -2.0e5
        u = mh2 - s - t
        a = stability.exact_heft(s, t, mh2)
        b = stability.exact_heft(s, u, mh2)
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
