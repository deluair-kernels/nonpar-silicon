from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, erfc, sqrt
from operator import index

from .core import result, sample
from .rank import exact


def allocations(total, caps):
    if len(caps) == 1:
        if 0 <= total <= caps[0]:
            yield (total,)
        return
    for i in range(max(0, total - sum(caps[1:])), min(total, caps[0]) + 1):
        for a in allocations(total - i, caps[1:]):
            yield (i,) + a


def multinomial(row):
    n = 0
    value = 1
    for t in row:
        n += t
        value *= comb(n, t)
    return value


def counts(table):
    try:
        a = [tuple(map(index, row)) for row in table]
    except TypeError:
        raise ValueError("expected integer cells") from None
    if (
        len(a) < 2
        or len(a[0]) < 2
        or any(len(row) != len(a[0]) or min(row) < 0 for row in a)
    ):
        raise ValueError("invalid table")
    return a


def _hypergeometric(a):
    # Adjacent hypergeometric probabilities as exact integer weights.
    m, n = map(sum, a)
    k = a[0][0] + a[1][0]
    observed = comb(m, a[0][0]) * comb(n, a[1][0])
    den = comb(m + n, k)
    start = max(0, k - n)
    weight = comb(m, start) * comb(n, k - start)
    tail = 0
    for i in range(start, min(m, k) + 1):
        if weight <= observed:
            tail += weight
        weight = weight * (m - i) * (k - i) // ((i + 1) * (n - k + i + 1))
    return result(observed / den, tail / den)


def fisher(table):
    a = counts(table)
    rows = sorted(filter(None, map(sum, a)))
    cols = sorted(filter(None, map(sum, zip(*a))))
    if not rows:
        raise ValueError("empty margins")
    if min(len(rows), len(cols)) == 1:
        return result(1, 1)
    a = [row for row in a if sum(row)]
    a = list(zip(*(col for col in zip(*a) if sum(col))))
    if len(rows) == len(cols) == 2:
        return _hypergeometric(a)
    if len(rows) < len(cols):
        rows, cols = cols, rows
        a = list(zip(*a))
    threshold = 1
    for row in a:
        threshold *= multinomial(row)
    den = multinomial(cols)

    # Network nodes are residual margins. Parallel paths have equal suffix laws.
    @lru_cache(None)
    def edges(i, caps):
        steps = Counter()
        for row in allocations(rows[i], caps):
            child = tuple(sorted(c - t for c, t in zip(caps, row)))
            steps[child, multinomial(row)] += 1
        return steps

    @lru_cache(None)
    def limits(i, caps):
        if i == len(rows) - 1:
            w = multinomial(caps)
            return w, w
        lo, hi = None, 0
        for child, w in edges(i, caps):
            l, h = limits(i + 1, child)
            lo = w * l if lo is None else min(lo, w * l)
            hi = max(hi, w * h)
        return lo, hi

    @lru_cache(None)
    def tail(i, caps, cut):
        lo, hi = limits(i, caps)
        if hi <= cut:
            return multinomial(caps)
        if lo > cut:
            return 0
        return sum(
            mult * w * tail(i + 1, child, cut // w)
            for (child, w), mult in edges(i, caps).items()
        )

    num = tail(0, tuple(cols), threshold)
    for fn in (tail, limits, edges):
        fn.cache_clear()
    return result(threshold / den, num / den)


def jonckheere(groups, alternative="increasing", method="auto"):
    groups = list(map(sample, groups))
    sizes = tuple(map(len, groups))
    if len(groups) < 2 or alternative not in ("increasing", "decreasing", "two-sided"):
        raise ValueError("invalid groups or alternative")
    n = sum(sizes)
    blocks = defaultdict(Counter)
    for i, g in enumerate(groups):
        for v in g:
            blocks[v][i] += 1

    def gain(prev, row):
        count = tied = score = 0
        for a, b in zip(prev, row):
            score += b * (2 * count + tied)
            count += a
            tied += b
        return score

    prev = [0] * len(groups)
    obs = 0
    for v in sorted(blocks):
        row = [blocks[v][i] for i in range(len(groups))]
        obs += gain(prev, row)
        prev = [a + b for a, b in zip(prev, row)]
    center = (n * n - sum(t * t for t in sizes)) // 2
    diff = obs - center
    totals = [sum(blocks[v].values()) for v in sorted(blocks)]
    if exact(method, n <= 12 and len(groups) <= 6):
        dp = {((0,) * len(groups), 0): 1}
        for t in totals:
            new = defaultdict(int)
            for (prev, s), c in dp.items():
                for row in allocations(t, tuple(a - b for a, b in zip(sizes, prev))):
                    end = tuple(a + b for a, b in zip(prev, row))
                    new[end, s + gain(prev, row)] += c * multinomial(row)
            dp = new

        def extreme(s):
            if alternative == "two-sided":
                return abs(s - center) >= abs(diff)
            return s >= obs if alternative == "increasing" else s <= obs

        p = sum(c for (_, s), c in dp.items() if extreme(s)) / multinomial(sizes)
    else:

        def moment(seq, fn):
            return sum(fn(t) for t in seq)

        def f(t):
            return t * (t - 1) * (2 * t + 5)

        var = (f(n) - moment(sizes, f) - moment(totals, f)) / 18
        for j in (2, 3):
            if n >= j:
                var += (
                    2
                    * sum(comb(t, j) for t in sizes)
                    * sum(comb(t, j) for t in totals)
                    / (j * comb(n, j))
                )
        z = diff / sqrt(var) if var > 0 else 0
        p = (
            erfc(abs(z) / sqrt(2))
            if alternative == "two-sided"
            else erfc((z if alternative == "increasing" else -z) / sqrt(2)) / 2
        )
        if len(blocks) == 1:
            p = 1
    return result(obs / 2, p)
