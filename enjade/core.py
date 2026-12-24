"""Exact toy model of coupled rigid/deformable contact displacement selection.

Inspired only by the abstract of EnJade (arXiv:2612.36140).  The model
here is defined by this lab, not by the paper: a 1-D chain of ``n`` rigid
bodies in front of a wall with a deformable pad.  Implicit dynamics
predicts a displacement ``p[i] >= 0`` for each body (positive = towards
the wall).  A selection ``x`` (with pad compression ``d``) is admissible
when

* ``0 <= x[i] <= p[i]``                     (retain at most the prediction)
* ``x[i] - x[i+1] <= gaps[i]``              (contact: rear body catches up)
* ``x[i+1] - x[i] <= joints[i]``            (joint: stretch limit)
* ``x[n-1] - d <= wall_gap``, ``0 <= d <= dmax``   (deformable pad)

Policies compared: global truncation (uniform scaling, one-shot and
successive per-impact), local truncation (each body against a frozen
neighbourhood, or against the neighbour's prediction), and joint
selection (the exact optimum).  All arithmetic is ``Fraction``.
"""

from fractions import Fraction
from itertools import combinations, product

F = Fraction


def _check(p, gaps, joints):
    n = len(p)
    assert n >= 1
    assert len(gaps) == n - 1 and len(joints) == n - 1
    assert all(v >= 0 for v in p)
    assert all(v >= 0 for v in gaps)
    assert all(v >= 0 for v in joints)
    return n


def violations(x, d, p, gaps, joints, wall_gap, dmax):
    """Total constraint violation (0 iff admissible), exact."""
    n = _check(p, gaps, joints)
    total = F(0)
    for i in range(n):
        total += max(F(0), -x[i]) + max(F(0), x[i] - p[i])
    for i in range(n - 1):
        total += max(F(0), x[i] - x[i + 1] - gaps[i])
        total += max(F(0), x[i + 1] - x[i] - joints[i])
    total += max(F(0), x[n - 1] - d - wall_gap)
    total += max(F(0), -d) + max(F(0), d - dmax)
    return total


def penetration(x, d, gaps, joints, wall_gap):
    """Contact/joint/wall over-closure only (ignores prediction bounds)."""
    total = F(0)
    for i in range(len(x) - 1):
        total += max(F(0), x[i] - x[i + 1] - gaps[i])
        total += max(F(0), x[i + 1] - x[i] - joints[i])
    total += max(F(0), x[-1] - d - wall_gap)
    return total


def retained(x, p):
    """Fraction of predicted motion retained (sum ratio; 1 if p is zero)."""
    sp = sum(p, F(0))
    if sp == 0:
        return F(1)
    return sum(x, F(0)) / sp


# ---------------------------------------------------------------- joint

def joint_selection(p, gaps, joints, wall_gap, dmax):
    """Componentwise-greatest admissible selection (exact).

    With all-positive weights this is the optimum for every weight
    vector at once: the feasible region is closed under componentwise
    maximum, so a greatest element exists and is found by constraint
    propagation.  Returns ``(x, d, jacobi_rounds)`` where rounds counts
    synchronous propagation sweeps until the fixed point.
    """
    n = _check(p, gaps, joints)
    x = list(p)
    d = dmax
    rounds = 0
    while True:
        rounds += 1
        nx = list(x)
        for i in range(n):
            if i + 1 < n:
                nx[i] = min(nx[i], x[i + 1] + gaps[i])
            if i > 0:
                nx[i] = min(nx[i], x[i - 1] + joints[i - 1])
        nx[n - 1] = min(nx[n - 1], wall_gap + d)
        if nx == x:
            break
        x = nx
    # smallest pad compression that admits x
    d = min(dmax, max(F(0), x[n - 1] - wall_gap))
    return x, d, rounds


def joint_selection_sweeps(p, gaps, joints, wall_gap, dmax):
    """Same greatest element via alternating Gauss-Seidel sweeps.

    A backward sweep enforces contact gaps and the wall, a forward
    sweep enforces joint stretch; neither alone suffices in general,
    so sweeps alternate until nothing changes.  Returns
    ``(x, d, sweeps)``.
    """
    n = _check(p, gaps, joints)
    x = list(p)
    sweeps = 0
    while True:
        before = list(x)
        sweeps += 1
        x[n - 1] = min(x[n - 1], wall_gap + dmax)
        for i in range(n - 2, -1, -1):
            x[i] = min(x[i], x[i + 1] + gaps[i])
        sweeps += 1
        for i in range(1, n):
            x[i] = min(x[i], x[i - 1] + joints[i - 1])
        if x == before:
            break
    d = min(dmax, max(F(0), x[n - 1] - wall_gap))
    return x, d, sweeps


# --------------------------------------------------------------- global

def _scale_factors(p, gaps, joints, wall_gap, dmax):
    """Per-constraint maximal uniform scale of the prediction."""
    factors = []
    for i in range(len(p) - 1):
        diff = p[i] - p[i + 1]
        if diff > 0:
            factors.append(gaps[i] / diff)
        if diff < 0:
            factors.append(joints[i] / (-diff))
    if p[-1] > 0:
        factors.append((wall_gap + dmax) / p[-1])
    return factors


def global_truncation(p, gaps, joints, wall_gap, dmax):
    """One-shot uniform scaling by the tightest constraint."""
    _check(p, gaps, joints)
    alpha = min([F(1)] + _scale_factors(p, gaps, joints, wall_gap, dmax))
    x = [alpha * v for v in p]
    d = min(dmax, max(F(0), x[-1] - wall_gap))
    return x, d, alpha


def global_successive(p, gaps, joints, wall_gap, dmax):
    """Resolve one impact at a time, scaling *all* motion each round.

    Each round takes the first violated constraint (contacts left to
    right, then joints, then wall) and scales the whole current
    selection by exactly the factor that fixes that one constraint.
    Returns ``(x, d, rounds)``.
    """
    n = _check(p, gaps, joints)
    x = list(p)
    rounds = 0
    while True:
        factor = None
        for i in range(n - 1):
            if x[i] - x[i + 1] > gaps[i]:
                factor = gaps[i] / (x[i] - x[i + 1])
                break
        if factor is None:
            for i in range(n - 1):
                if x[i + 1] - x[i] > joints[i]:
                    factor = joints[i] / (x[i + 1] - x[i])
                    break
        if factor is None and x[n - 1] > wall_gap + dmax:
            factor = (wall_gap + dmax) / x[n - 1]
        if factor is None:
            break
        rounds += 1
        assert rounds <= 10000
        x = [factor * v for v in x]
        if all(v == 0 for v in x):
            break
    d = min(dmax, max(F(0), x[-1] - wall_gap))
    return x, d, rounds


# ---------------------------------------------------------------- local

def local_truncation(p, gaps, joints, wall_gap, dmax, use_pad=True):
    """Each body truncated against a frozen neighbourhood.

    Body ``i`` may close at most ``gaps[i]`` towards a neighbour
    assumed stationary and stretch at most ``joints[i-1]`` away from
    the stationary body behind it; the last body may use the pad.
    The result is always admissible, but feasible motion that needs
    the neighbour to move away is suppressed.
    """
    n = _check(p, gaps, joints)
    x = []
    for i in range(n):
        cap = p[i]
        if i + 1 < n:
            cap = min(cap, gaps[i])
        else:
            cap = min(cap, wall_gap + (dmax if use_pad else F(0)))
        if i > 0:
            cap = min(cap, joints[i - 1])
        x.append(cap)
    d = min(dmax, max(F(0), x[-1] - wall_gap))
    return x, d


def local_predicted(p, gaps, joints, wall_gap, dmax):
    """Each body truncated against the neighbours' *predictions*.

    ``x[i] <= gaps[i] + p[i+1]`` and ``x[i] <= joints[i-1] + p[i-1]``:
    no suppression, but if a neighbour is itself truncated the pair
    can penetrate or over-stretch.
    """
    n = _check(p, gaps, joints)
    x = []
    for i in range(n):
        cap = p[i]
        if i + 1 < n:
            cap = min(cap, gaps[i] + p[i + 1])
        else:
            cap = min(cap, wall_gap + dmax)
        if i > 0:
            cap = min(cap, joints[i - 1] + p[i - 1])
        x.append(cap)
    d = min(dmax, max(F(0), x[-1] - wall_gap))
    return x, d


# ------------------------------------------------- exact LP (trade-offs)

def _solve_linear(rows, rhs):
    """Exact Gaussian elimination; None if singular."""
    m = len(rows)
    a = [list(rows[i]) + [rhs[i]] for i in range(m)]
    for col in range(m):
        piv = next((r for r in range(col, m) if a[r][col] != 0), None)
        if piv is None:
            return None
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [v / pv for v in a[col]]
        for r in range(m):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [a[r][k] - f * a[col][k] for k in range(m + 1)]
    return [a[i][m] for i in range(m)]


def lp_optimum(p, gaps, joints, wall_gap, dmax, weights, pad_penalty=F(0),
               budget=None):
    """Exact LP optimum by vertex enumeration (small n only).

    Maximise ``sum(weights[i]*x[i]) - pad_penalty*d`` subject to
    admissibility and optionally ``sum(x) <= budget``.  Needed only
    when there is a real trade-off (pad penalty, budget, or a negative
    weight); with positive weights and no penalty/budget the greatest
    element above is optimal for all weights simultaneously.
    Returns ``(x, d, objective, vertices_checked)``.
    """
    n = _check(p, gaps, joints)
    dim = n + 1  # x..., d
    cons = []  # (coeffs, rhs): coeffs . z <= rhs
    for i in range(n):
        row = [F(0)] * dim
        row[i] = F(1)
        cons.append((row, p[i]))
        row = [F(0)] * dim
        row[i] = F(-1)
        cons.append((row, F(0)))
    for i in range(n - 1):
        row = [F(0)] * dim
        row[i] = F(1)
        row[i + 1] = F(-1)
        cons.append((row, gaps[i]))
        row = [F(0)] * dim
        row[i + 1] = F(1)
        row[i] = F(-1)
        cons.append((row, joints[i]))
    row = [F(0)] * dim
    row[n - 1] = F(1)
    row[n] = F(-1)
    cons.append((row, wall_gap))
    row = [F(0)] * dim
    row[n] = F(1)
    cons.append((row, dmax))
    row = [F(0)] * dim
    row[n] = F(-1)
    cons.append((row, F(0)))
    if budget is not None:
        row = [F(1)] * n + [F(0)]
        cons.append((row, budget))
    obj = list(weights) + [-pad_penalty]
    best = None
    checked = 0
    for subset in combinations(range(len(cons)), dim):
        checked += 1
        z = _solve_linear([cons[k][0] for k in subset],
                          [cons[k][1] for k in subset])
        if z is None:
            continue
        if all(sum(c[j] * z[j] for j in range(dim)) <= rhs
               for c, rhs in cons):
            val = sum(obj[j] * z[j] for j in range(dim))
            if best is None or val > best[0]:
                best = (val, z)
    assert best is not None
    val, z = best
    x = z[:n]
    d = min(dmax, max(F(0), x[n - 1] - wall_gap))
    if pad_penalty == 0:
        val = sum(weights[i] * x[i] for i in range(n))
    return x, d, val, checked


def vertex_count(n, budget=False):
    """Number of vertex candidates the LP enumeration checks."""
    from math import comb
    m = 2 * n + 2 * (n - 1) + 3 + (1 if budget else 0)
    return comb(m, n + 1)


# --------------------------------------------------------------- census

def census_profiles(levels, n):
    """All predicted profiles with entries in ``levels`` (skip all-zero)."""
    for prof in product(levels, repeat=n):
        if any(v != 0 for v in prof):
            yield list(prof)


def policy_census(levels, gaps, joints, wall_gap, dmax):
    """Mean retained motion per policy over all predicted profiles."""
    n = len(gaps) + 1
    totals = {"joint": F(0), "global": F(0), "successive": F(0),
              "local": F(0), "local_pred": F(0)}
    pen = {"local_pred": F(0)}
    strict = {"joint>global": 0, "joint>local": 0, "joint==global": 0,
              "local_pred_pen": 0}
    count = 0
    for p in census_profiles(levels, n):
        count += 1
        xj, _, _ = joint_selection(p, gaps, joints, wall_gap, dmax)
        xg, _, _ = global_truncation(p, gaps, joints, wall_gap, dmax)
        xs, _, _ = global_successive(p, gaps, joints, wall_gap, dmax)
        xl, _ = local_truncation(p, gaps, joints, wall_gap, dmax)
        xp, dp = local_predicted(p, gaps, joints, wall_gap, dmax)
        rj, rg, rs, rl, rp = (retained(x, p) for x in (xj, xg, xs, xl, xp))
        totals["joint"] += rj
        totals["global"] += rg
        totals["successive"] += rs
        totals["local"] += rl
        totals["local_pred"] += rp
        pen["local_pred"] += penetration(xp, dp, gaps, joints, wall_gap)
        strict["joint>global"] += rj > rg
        strict["joint>local"] += rj > rl
        strict["joint==global"] += rj == rg
        strict["local_pred_pen"] += penetration(
            xp, dp, gaps, joints, wall_gap) > 0
    means = {k: v / count for k, v in totals.items()}
    return count, means, pen["local_pred"] / count, strict


def active_constraints(x, d, p, gaps, joints, wall_gap, dmax):
    """Which constraint families bind at a selection."""
    n = len(p)
    return {
        "prediction": sum(1 for i in range(n) if x[i] == p[i]),
        "contact": sum(1 for i in range(n - 1)
                       if x[i] - x[i + 1] == gaps[i]),
        "joint": sum(1 for i in range(n - 1)
                     if x[i + 1] - x[i] == joints[i]),
        "wall": x[n - 1] - d == wall_gap,
        "pad_max": d == dmax,
    }
