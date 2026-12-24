import itertools
import unittest
from fractions import Fraction as F

from enjade.core import (
    active_constraints, census_profiles, global_successive,
    global_truncation, joint_selection, joint_selection_sweeps,
    local_predicted, local_truncation, lp_optimum, penetration,
    policy_census, retained, vertex_count, violations,
)

LEVELS = [F(0), F(1), F(2), F(3)]
CASES = [
    ([F(1)] * 2, [F(10)] * 2, F(1), F(1)),
    ([F(0)] * 2, [F(10)] * 2, F(0), F(1)),
    ([F(1)] * 2, [F(0)] * 2, F(1), F(1)),
    ([F(1, 2)] * 2, [F(1, 2)] * 2, F(1, 2), F(1, 2)),
]


class TestJointSelection(unittest.TestCase):
    def test_canonical_touching_chain(self):
        p = [F(3)] * 3
        x, d, _ = joint_selection(p, [F(0)] * 2, [F(10)] * 2, F(0), F(1))
        self.assertEqual(x, [F(1)] * 3)
        self.assertEqual(d, F(1))
        self.assertEqual(retained(x, p), F(1, 3))

    def test_no_pad_no_motion_when_touching(self):
        x, d, _ = joint_selection([F(3)] * 3, [F(0)] * 2, [F(10)] * 2,
                                  F(0), F(0))
        self.assertEqual(x, [F(0)] * 3)

    def test_admissible_and_dominates_policies_census(self):
        for gaps, joints, wall, dmax in CASES:
            for p in census_profiles(LEVELS, 3):
                xj, dj, _ = joint_selection(p, gaps, joints, wall, dmax)
                self.assertEqual(
                    violations(xj, dj, p, gaps, joints, wall, dmax), 0)
                for x in (global_truncation(p, gaps, joints, wall, dmax)[0],
                          local_truncation(p, gaps, joints, wall, dmax)[0]):
                    self.assertTrue(all(a >= b for a, b in zip(xj, x)))

    def test_sweeps_match_jacobi(self):
        for gaps, joints, wall, dmax in CASES:
            for p in census_profiles(LEVELS, 3):
                xj, _, _ = joint_selection(p, gaps, joints, wall, dmax)
                xw, _, _ = joint_selection_sweeps(p, gaps, joints, wall, dmax)
                self.assertEqual(xj, xw)

    def test_greatest_element_optimal_for_positive_weights(self):
        # LP optimum objective equals greatest-element objective.
        for w in itertools.product([F(1), F(5)], repeat=3):
            for p in census_profiles([F(0), F(2), F(3)], 3):
                _, _, obj, _ = lp_optimum(p, [F(1)] * 2, [F(1)] * 2,
                                          F(1), F(1), list(w))
                xj, _, _ = joint_selection(p, [F(1)] * 2, [F(1)] * 2,
                                           F(1), F(1))
                self.assertEqual(
                    obj, sum(wi * xi for wi, xi in zip(w, xj)))

    def test_jacobi_rounds_touching_chain(self):
        for n in range(2, 8):
            _, _, r = joint_selection([F(2)] * n, [F(0)] * (n - 1),
                                      [F(10)] * (n - 1), F(0), F(1))
            self.assertEqual(r, n + 1)


class TestGlobalTruncation(unittest.TestCase):
    def test_alpha_is_tightest_ratio(self):
        p = [F(3), F(1), F(3)]
        x, d, a = global_truncation(p, [F(1)] * 2, [F(1)] * 2, F(1), F(1))
        # contact diff 2 -> 1/2; joint diff 2 -> 1/2; wall 2/3
        self.assertEqual(a, F(1, 2))
        self.assertEqual(violations(x, d, p, [F(1)] * 2, [F(1)] * 2,
                                    F(1), F(1)), 0)

    def test_successive_equals_one_shot_census(self):
        for gaps, joints, wall, dmax in CASES:
            for p in census_profiles(LEVELS, 3):
                xs, _, _ = global_successive(p, gaps, joints, wall, dmax)
                xg, _, _ = global_truncation(p, gaps, joints, wall, dmax)
                self.assertEqual(xs, xg)

    def test_successive_rounds_constructed(self):
        # diffs 1,2,4 with gaps 1: ratios 1, 1/2, 1/4 in scan order
        p = [F(7), F(6), F(4), F(0)]
        xs, _, rs = global_successive(p, [F(1)] * 3, [F(100)] * 3,
                                      F(100), F(0))
        self.assertEqual(rs, 2)  # first diff already feasible (ratio 1)
        p = [F(15), F(14), F(12), F(8), F(0)]
        xs, _, rs = global_successive(p, [F(1)] * 4, [F(100)] * 4,
                                      F(100), F(0))
        self.assertEqual(rs, 3)
        xj, _, _ = joint_selection(p, [F(1)] * 4, [F(100)] * 4, F(100), F(0))
        self.assertEqual(xj, [F(4), F(3), F(2), F(1), F(0)])
        self.assertGreater(retained(xj, p), retained(xs, p))

    def test_global_suppresses_upstream(self):
        # rear bodies could move into the gap; uniform scaling cannot
        p = [F(8), F(4), F(2)]
        xg, _, a = global_truncation(p, [F(1)] * 2, [F(100)] * 2,
                                     F(100), F(0))
        xj, _, _ = joint_selection(p, [F(1)] * 2, [F(100)] * 2, F(100), F(0))
        self.assertEqual(a, F(1, 4))
        self.assertEqual(xj, [F(4), F(3), F(2)])
        self.assertEqual(retained(xj, p), F(9, 14))
        self.assertEqual(retained(xg, p), F(1, 4))


class TestLocalTruncation(unittest.TestCase):
    def test_local_always_admissible_census(self):
        for gaps, joints, wall, dmax in CASES:
            for p in census_profiles(LEVELS, 3):
                x, d = local_truncation(p, gaps, joints, wall, dmax)
                self.assertEqual(
                    violations(x, d, p, gaps, joints, wall, dmax), 0)

    def test_local_suppression_grows_with_chain(self):
        for n in range(1, 9):
            p = [F(2)] * n
            xl, _ = local_truncation(p, [F(0)] * (n - 1), [F(10)] * (n - 1),
                                     F(0), F(2))
            self.assertEqual(retained(xl, p), F(1, n))

    def test_local_predicted_can_penetrate(self):
        c, m, pen, s = policy_census(LEVELS, [F(0)] * 2, [F(10)] * 2,
                                     F(0), F(1))
        self.assertEqual(s["local_pred_pen"], 29)
        self.assertGreater(m["local_pred"], m["joint"])  # bought by overlap
        self.assertGreater(pen, 0)

    def test_local_predicted_no_penetration_when_prediction_feasible(self):
        p = [F(1), F(1), F(1)]
        x, d = local_predicted(p, [F(1)] * 2, [F(1)] * 2, F(1), F(1))
        self.assertEqual(penetration(x, d, [F(1)] * 2, [F(1)] * 2, F(1)), 0)


class TestCensusNumbers(unittest.TestCase):
    def test_census_means_loose(self):
        c, m, pen, s = policy_census(LEVELS, [F(1)] * 2, [F(10)] * 2,
                                     F(1), F(1))
        self.assertEqual(c, 63)
        self.assertAlmostEqual(float(m["joint"]), 0.8231, places=3)
        self.assertAlmostEqual(float(m["global"]), 0.7196, places=3)
        self.assertAlmostEqual(float(m["local"]), 0.6555, places=3)
        self.assertEqual(s["joint>global"], 32)
        self.assertEqual(s["joint>local"], 36)

    def test_census_means_touching(self):
        c, m, pen, s = policy_census(LEVELS, [F(0)] * 2, [F(10)] * 2,
                                     F(0), F(1))
        self.assertAlmostEqual(float(m["joint"]), 0.3756, places=3)
        self.assertAlmostEqual(float(m["global"]), 0.1481, places=3)
        self.assertAlmostEqual(float(m["local"]), 0.1840, places=3)

    def test_joint_limit_census(self):
        means = {}
        for j in [F(0), F(1), F(10)]:
            tot, c = F(0), 0
            for p in census_profiles(LEVELS, 3):
                x, _, _ = joint_selection(p, [F(1)] * 2, [j] * 2, F(1), F(1))
                tot += retained(x, p)
                c += 1
            means[j] = tot / c
        self.assertLess(means[F(0)], means[F(1)])
        self.assertLess(means[F(1)], means[F(10)])
        self.assertAlmostEqual(float(means[F(0)]), 0.5053, places=3)


class TestTradeoffs(unittest.TestCase):
    def test_pad_penalty_threshold_touching(self):
        # marginal value of pad = 3 bodies moving together
        for lam, d_expected in [(F(5, 2), F(2)), (F(3), F(0)), (F(4), F(0))]:
            x, d, obj, _ = lp_optimum([F(3)] * 3, [F(0)] * 2, [F(10)] * 2,
                                      F(0), F(2), [F(1)] * 3,
                                      pad_penalty=lam)
            self.assertEqual(d, d_expected)

    def test_pad_penalty_gap_softens_threshold(self):
        x, d, obj, _ = lp_optimum([F(3)] * 3, [F(1)] * 2, [F(10)] * 2,
                                  F(0), F(2), [F(1)] * 3, pad_penalty=F(3))
        self.assertEqual((x, d), ([F(3), F(2), F(1)], F(1)))
        x, d, obj, _ = lp_optimum([F(3)] * 3, [F(1)] * 2, [F(10)] * 2,
                                  F(0), F(2), [F(1)] * 3, pad_penalty=F(4))
        self.assertEqual((x, d), ([F(2), F(1), F(0)], F(0)))

    def test_budget_reallocation_gain(self):
        p, gaps, joints = [F(3)] * 3, [F(1)] * 2, [F(10)] * 2
        x, d, obj, _ = lp_optimum(p, gaps, joints, F(1), F(1),
                                  [F(1), F(1), F(5)], budget=F(3))
        self.assertEqual(obj, F(11))
        xg, _, _ = global_truncation(p, gaps, joints, F(1), F(1))
        scale = F(3) / sum(xg, F(0))
        gobj = sum(w * scale * v for w, v in zip([F(1), F(1), F(5)], xg))
        self.assertEqual(gobj, F(7))

    def test_budget_uniform_weights_no_gain(self):
        p, gaps, joints = [F(3)] * 3, [F(1)] * 2, [F(10)] * 2
        for budget in [F(2), F(3), F(4), F(5)]:
            _, _, obj, _ = lp_optimum(p, gaps, joints, F(1), F(1),
                                      [F(1)] * 3, budget=budget)
            self.assertEqual(obj, budget)

    def test_negative_weight_breaks_greatest_element(self):
        p, gaps, joints = [F(3)] * 3, [F(1)] * 2, [F(1)] * 2
        x, d, obj, _ = lp_optimum(p, gaps, joints, F(1), F(1),
                                  [F(1), F(-2), F(1)])
        self.assertEqual((x, obj), ([F(1), F(0), F(1)], F(2)))
        xj, _, _ = joint_selection(p, gaps, joints, F(1), F(1))
        self.assertLess(sum(w * v for w, v in
                            zip([F(1), F(-2), F(1)], xj)), obj)

    def test_vertex_count_growth(self):
        self.assertEqual(vertex_count(3), 715)
        self.assertEqual(vertex_count(5), 54264)
        self.assertGreater(vertex_count(8), 10 ** 7)


class TestRobustness(unittest.TestCase):
    def test_gap_overestimate_penetrates_everywhere(self):
        for e in [F(1, 4), F(1, 2), F(1)]:
            any_pen = 0
            for p in census_profiles(LEVELS, 3):
                x, d, _ = joint_selection(p, [e] * 2, [F(10)] * 2, e, F(1))
                any_pen += penetration(x, d, [F(0)] * 2, [F(10)] * 2,
                                       F(0)) > 0
            self.assertEqual(any_pen, 63)

    def test_safety_margin_eliminates_penetration(self):
        # plan gap 1/2, true gaps in {1/2, 1, 3/2}: never penetrate
        for p in census_profiles([F(0), F(2), F(4)], 3):
            x, d, _ = joint_selection(p, [F(1, 2)] * 2, [F(10)] * 2,
                                      F(1, 2), F(1))
            for tg in itertools.product([F(1, 2), F(1), F(3, 2)], repeat=3):
                self.assertEqual(
                    penetration(x, d, [tg[0], tg[1]], [F(10)] * 2, tg[2]), 0)

    def test_active_constraints_canonical(self):
        p = [F(3)] * 3
        x, d, _ = joint_selection(p, [F(0)] * 2, [F(10)] * 2, F(0), F(1))
        ac = active_constraints(x, d, p, [F(0)] * 2, [F(10)] * 2, F(0), F(1))
        self.assertEqual(ac["contact"], 2)
        self.assertTrue(ac["wall"] and ac["pad_max"])
        self.assertEqual(ac["joint"], 0)


if __name__ == "__main__":
    unittest.main()
