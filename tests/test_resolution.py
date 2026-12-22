import unittest
from collections import Counter
from itertools import combinations

from resolution.core import (
    affine_plane_3, count_resolutions, degrees, fano_plane,
    find_resolution, first_fit_resolution, greedy_resolution,
    is_regular, latin_cells, latin_squares, pair_degrees,
    parallel_classes, partition_upper_bound, planted_3partite,
    planted_regular, steiner_triple_systems, swap_mix,
    swap_mix_3partite,
)


class TestSteiner(unittest.TestCase):
    def test_sts7_census(self):
        systems = steiner_triple_systems(7)
        self.assertEqual(len(systems), 30)
        self.assertTrue(all(count_resolutions(s, 7) == 0 for s in systems))

    def test_sts9_census_all_unique_resolution(self):
        systems = steiner_triple_systems(9)
        self.assertEqual(len(systems), 840)
        self.assertTrue(all(count_resolutions(s, 9) == 1 for s in systems))

    def test_affine_plane_is_sts9(self):
        blocks = affine_plane_3()
        self.assertEqual(len(blocks), 12)
        pairs = [p for b in blocks for p in combinations(b, 2)]
        self.assertEqual(len(pairs), len(set(pairs)))
        self.assertEqual(len(set(pairs)), 36)

    def test_parallel_classes_partition_blocks(self):
        blocks = affine_plane_3()
        pcs = parallel_classes(blocks, 9)
        self.assertEqual(len(pcs), 4)
        for b in blocks:
            self.assertEqual(sum(1 for pc in pcs if b in pc), 1)

    def test_fano_not_resolvable(self):
        self.assertEqual(count_resolutions(fano_plane(), 7), 0)


class TestLatin(unittest.TestCase):
    def test_q2_none_resolvable(self):
        squares = latin_squares(2)
        self.assertEqual(len(squares), 2)
        self.assertTrue(all(count_resolutions(latin_cells(s), 6) == 0 for s in squares))

    def test_q3_all_unique(self):
        squares = latin_squares(3)
        self.assertEqual(len(squares), 12)
        self.assertTrue(all(count_resolutions(latin_cells(s), 9) == 1 for s in squares))

    def test_q4_quarter_resolvable_exactly_two(self):
        squares = latin_squares(4)
        self.assertEqual(len(squares), 576)
        counts = Counter(count_resolutions(latin_cells(s), 12) for s in squares)
        self.assertEqual(counts, Counter({0: 432, 2: 144}))

    def test_first_fit_matches_exact_on_q4_census(self):
        squares = latin_squares(4)
        exact = sum(count_resolutions(latin_cells(s), 12) > 0 for s in squares)
        ff = sum(first_fit_resolution(latin_cells(s), 12) for s in squares)
        self.assertEqual(ff, exact)


class TestRandomModels(unittest.TestCase):
    def test_planted_is_regular_and_resolvable(self):
        for r in (2, 3, 4):
            e = planted_regular(12, r, seed=100 + r)
            if e is None:
                continue
            self.assertTrue(is_regular(e, 12))
            self.assertGreaterEqual(count_resolutions(e, 12), 1)

    def test_swap_preserves_degrees_and_simplicity(self):
        e = planted_regular(12, 3, seed=3)
        self.assertIsNotNone(e)
        e2 = swap_mix(e, 32, seed=1)
        self.assertEqual(degrees(e2, 12), degrees(e, 12))
        self.assertEqual(len(set(e2)), len(e2))

    def test_3partite_swap_preserves_parts_and_degrees(self):
        e = planted_3partite(4, 3, seed=2)
        self.assertIsNotNone(e)
        e2 = swap_mix_3partite(e, 4, 32, seed=1)
        self.assertEqual(degrees(e2, 12), degrees(e, 12))
        for a, b, c in e2:
            self.assertTrue(0 <= a < 4 and 4 <= b < 8 and 8 <= c < 12)

    def test_find_resolution_classes_are_matchings(self):
        e = planted_regular(12, 3, seed=3)
        classes = find_resolution(e, 12)
        self.assertIsNotNone(classes)
        flat = [x for cls in classes for x in cls]
        self.assertEqual(sorted(flat), sorted(e))
        for cls in classes:
            self.assertEqual(len(set(v for x in cls for v in x)), 12)

    def test_greedy_succeeds_on_planted(self):
        e = planted_regular(12, 3, seed=3)
        self.assertTrue(greedy_resolution(e, 12, seed=0))


class TestBoundsAndDegrees(unittest.TestCase):
    def test_partition_upper_bound(self):
        self.assertEqual(partition_upper_bound(12, 3), 15400)
        self.assertEqual(partition_upper_bound(10, 3), 0)

    def test_actual_below_bound_sts9(self):
        self.assertLess(count_resolutions(affine_plane_3(), 9),
                        partition_upper_bound(12, 3))

    def test_pair_degrees_sts9_all_one(self):
        self.assertTrue(all(d == 1 for d in pair_degrees(affine_plane_3(), 9)))

    def test_non_divisible_n(self):
        self.assertEqual(count_resolutions([(0, 1, 2)], 7), 0)
        self.assertIsNone(find_resolution([(0, 1, 2)], 7))


if __name__ == "__main__":
    unittest.main()
