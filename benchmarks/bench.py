"""Eight exact tables for enjade-lab.  Run: python3 -m benchmarks.bench"""

from collections import Counter
from fractions import Fraction as F
import itertools

from enjade.core import (
    active_constraints, census_profiles, global_successive,
    global_truncation, joint_selection, joint_selection_sweeps,
    local_predicted, local_truncation, lp_optimum, penetration,
    policy_census, retained, vertex_count,
)

LEVELS = [F(0), F(1), F(2), F(3)]


def pct(x):
    return f"{float(x) * 100:6.2f}%"


def vec(x):
    return "(" + ", ".join(str(v) for v in x) + ")"


def t1_canonical():
    print("== T1 canonical chain p=(3,3,3), gaps=0, wall=0, loose joints ==")
    p = [F(3)] * 3
    for dmax in [F(0), F(1, 2), F(1), F(2), F(3)]:
        xj, dj, _ = joint_selection(p, [F(0)] * 2, [F(10)] * 2, F(0), dmax)
        xg, _, a = global_truncation(p, [F(0)] * 2, [F(10)] * 2, F(0), dmax)
        xl, _ = local_truncation(p, [F(0)] * 2, [F(10)] * 2, F(0), dmax)
        print(f"dmax={str(dmax):>4} joint {vec(xj)} {pct(retained(xj, p))} "
              f"global alpha={a} {pct(retained(xg, p))} "
              f"local {vec(xl)} {pct(retained(xl, p))}")
    print("chain length, p=2 each, gaps=0, wall=0, dmax=2 (pad admits all):")
    for n in range(1, 9):
        p = [F(2)] * n
        xj, _, _ = joint_selection(p, [F(0)] * (n - 1), [F(10)] * (n - 1),
                                   F(0), F(2))
        xl, _ = local_truncation(p, [F(0)] * (n - 1), [F(10)] * (n - 1),
                                 F(0), F(2))
        print(f" n={n} joint {pct(retained(xj, p))} local "
              f"{pct(retained(xl, p))}")


def t2_census():
    print("\n== T2 census 63 profiles p_i in {0,1,2,3}, mean retained ==")
    cases = [
        ("gaps=1 joints=10 wall=1 dmax=1", [F(1)] * 2, [F(10)] * 2, F(1), F(1)),
        ("gaps=0 joints=10 wall=0 dmax=1", [F(0)] * 2, [F(10)] * 2, F(0), F(1)),
        ("gaps=1 joints=0 wall=1 dmax=1", [F(1)] * 2, [F(0)] * 2, F(1), F(1)),
        ("gaps=1/2 joints=1/2 wall=1/2 dmax=1/2",
         [F(1, 2)] * 2, [F(1, 2)] * 2, F(1, 2), F(1, 2)),
    ]
    for label, gaps, joints, wall, dmax in cases:
        c, m, pen, s = policy_census(LEVELS, gaps, joints, wall, dmax)
        print(f"{label}: joint {pct(m['joint'])} global {pct(m['global'])} "
              f"local {pct(m['local'])} local-pred {pct(m['local_pred'])} "
              f"(mean penetration {float(pen):.4f}, "
              f"{s['local_pred_pen']}/{c} profiles penetrate); "
              f"joint>global {s['joint>global']}/{c}, "
              f"joint>local {s['joint>local']}/{c}")


def t3_successive():
    print("\n== T3 successive global truncation: same motion, extra rounds ==")
    for label, gaps, joints, wall, dmax in [
            ("loose", [F(1)] * 2, [F(10)] * 2, F(1), F(1)),
            ("tight", [F(1, 2)] * 2, [F(1, 2)] * 2, F(1, 2), F(1, 2))]:
        rc, eq, c = Counter(), 0, 0
        for p in census_profiles(LEVELS, 3):
            xs, _, rs = global_successive(p, gaps, joints, wall, dmax)
            xg, _, _ = global_truncation(p, gaps, joints, wall, dmax)
            rc[rs] += 1
            eq += xs == xg
            c += 1
        print(f"{label}: successive == one-shot in {eq}/{c} profiles, "
              f"rounds {dict(sorted(rc.items()))}")
    print("constructed decreasing ratios (diffs 1,2,4,... gaps=1):")
    for n in range(2, 8):
        diffs = [F(2) ** i for i in range(n - 1)]
        p = [sum(diffs[i:], F(0)) for i in range(n - 1)] + [F(0)]
        gaps, joints = [F(1)] * (n - 1), [F(100)] * (n - 1)
        xs, _, rs = global_successive(p, gaps, joints, F(100), F(0))
        xj, _, rj = joint_selection(p, gaps, joints, F(100), F(0))
        print(f" n={n} p={vec(p)} successive rounds={rs} "
              f"retained {pct(retained(xs, p))}; joint {vec(xj)} "
              f"{pct(retained(xj, p))} (jacobi rounds {rj})")


def t4_pad():
    print("\n== T4 deformable pad: capacity census + penalty threshold ==")
    for dmax in [F(0), F(1, 2), F(1), F(2), F(4)]:
        c, m, pen, s = policy_census(LEVELS, [F(0)] * 2, [F(10)] * 2,
                                     F(0), dmax)
        print(f"touching chain dmax={str(dmax):>4}: joint {pct(m['joint'])} "
              f"global {pct(m['global'])} local {pct(m['local'])}")
    for label, gaps in [("gaps=0", [F(0)] * 2), ("gaps=1", [F(1)] * 2)]:
        print(f"pad penalty lambda, p=(3,3,3) {label} wall=0 dmax=2:")
        for lam in [F(0), F(1), F(2), F(5, 2), F(3), F(4)]:
            x, d, obj, _ = lp_optimum([F(3)] * 3, gaps, [F(10)] * 2, F(0),
                                      F(2), [F(1)] * 3, pad_penalty=lam)
            print(f" lambda={str(lam):>4} x={vec(x)} d={d} obj={obj} "
                  f"retained {pct(retained(x, [F(3)] * 3))}")


def t5_joints():
    print("\n== T5 joint stretch limit census (gaps=1 wall=1 dmax=1) ==")
    for j in [F(0), F(1, 2), F(1), F(2), F(10)]:
        tot, act_j, act_c, c = F(0), 0, 0, 0
        for p in census_profiles(LEVELS, 3):
            x, d, _ = joint_selection(p, [F(1)] * 2, [j] * 2, F(1), F(1))
            ac = active_constraints(x, d, p, [F(1)] * 2, [j] * 2, F(1), F(1))
            tot += retained(x, p)
            act_j += ac["joint"] > 0
            act_c += ac["contact"] > 0
            c += 1
        print(f"joint limit={str(j):>4}: mean retained {pct(tot / c)}, "
              f"joint binds {act_j}/{c}, contact binds {act_c}/{c}")


def t6_tradeoffs():
    print("\n== T6 real trade-offs: budget and negative weight (exact LP) ==")
    p, gaps, joints = [F(3)] * 3, [F(1)] * 2, [F(10)] * 2
    xg, _, _ = global_truncation(p, gaps, joints, F(1), F(1))
    for budget in [F(2), F(3), F(4), F(5), F(6)]:
        scale = min(F(1), budget / sum(xg, F(0)))
        xgs = [scale * v for v in xg]
        for w in [[F(1)] * 3, [F(1), F(1), F(5)], [F(5), F(1), F(1)]]:
            x, d, obj, _ = lp_optimum(p, gaps, joints, F(1), F(1), w,
                                      budget=budget)
            gobj = sum(wi * xi for wi, xi in zip(w, xgs))
            print(f"budget={budget} w={vec(w)} LP {vec(x)} obj={obj}; "
                  f"global-scaled obj={gobj}; gain {obj - gobj}")
    for w in [[F(1), F(-2), F(1)], [F(1), F(-1, 2), F(1)]]:
        x, d, obj, _ = lp_optimum(p, gaps, [F(1)] * 2, F(1), F(1), w)
        xj, _, _ = joint_selection(p, gaps, [F(1)] * 2, F(1), F(1))
        print(f"negative weight w={vec(w)}: LP {vec(x)} obj={obj}; "
              f"greatest element {vec(xj)} obj="
              f"{sum(wi * xi for wi, xi in zip(w, xj))}")


def t7_budget():
    print("\n== T7 fixed computational budget: propagation vs enumeration ==")
    for n in range(2, 9):
        print(f"n={n}: LP vertex candidates {vertex_count(n):>10}, "
              f"grid census 5^(n+1) {5 ** (n + 1):>10}, "
              f"jacobi worst rounds {n + 1} (touching chain)")
    for n in [3, 4, 5]:
        worst_j = worst_s = 0
        tot_j = c = 0
        for p in census_profiles([F(0), F(2)], n):
            _, _, rj = joint_selection(p, [F(0)] * (n - 1), [F(0)] * (n - 1),
                                       F(0), F(1))
            _, _, rs = joint_selection_sweeps(
                p, [F(0)] * (n - 1), [F(0)] * (n - 1), F(0), F(1))
            worst_j, worst_s = max(worst_j, rj), max(worst_s, rs)
            tot_j += rj
            c += 1
        print(f"binary census n={n}: jacobi worst {worst_j} mean "
              f"{float(F(tot_j, c)):.2f}, alternating sweeps worst {worst_s}")


def t8_robustness():
    print("\n== T8 gap estimation error and safety margin ==")
    for e in [F(0), F(1, 4), F(1, 2), F(1)]:
        tot_pen, tot_ret, any_pen, c = F(0), F(0), 0, 0
        for p in census_profiles(LEVELS, 3):
            x, d, _ = joint_selection(p, [e] * 2, [F(10)] * 2, e, F(1))
            pen = penetration(x, d, [F(0)] * 2, [F(10)] * 2, F(0))
            tot_pen += pen
            tot_ret += retained(x, p)
            any_pen += pen > 0
            c += 1
        print(f"overestimate gaps by {str(e):>4} (true 0): mean penetration "
              f"{float(tot_pen / c):.4f}, any {any_pen}/{c}, "
              f"retained {pct(tot_ret / c)}")
    for s in [F(0), F(1, 4), F(1, 2), F(3, 4)]:
        ghat = max(F(0), F(1) - s)
        tot_pen, tot_ret, any_pen, c = F(0), F(0), 0, 0
        for p in census_profiles([F(0), F(2), F(4)], 3):
            x, d, _ = joint_selection(p, [ghat] * 2, [F(10)] * 2, ghat, F(1))
            for tg in itertools.product([F(1, 2), F(1), F(3, 2)], repeat=3):
                pen = penetration(x, d, [tg[0], tg[1]], [F(10)] * 2, tg[2])
                tot_pen += pen
                tot_ret += retained(x, p)
                any_pen += pen > 0
                c += 1
        print(f"margin s={str(s):>4} (plan gap {ghat}, true in "
              f"{{1/2,1,3/2}}): mean penetration {float(tot_pen / c):.4f}, "
              f"any {any_pen}/{c} {pct(F(any_pen, c))}, "
              f"retained {pct(tot_ret / c)}")


if __name__ == "__main__":
    t1_canonical()
    t2_census()
    t3_successive()
    t4_pad()
    t5_joints()
    t6_tradeoffs()
    t7_budget()
    t8_robustness()
