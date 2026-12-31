from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from math import comb, sqrt
from .core import sample, paired, ranks, ties, result, normal


def exact(method, small):
    if method not in ("auto", "exact", "asymptotic"):
        raise ValueError("invalid method")
    return method == "exact" or method == "auto" and small


def shift(x, y):
    # Select from sorted rows of the implicit pairwise difference matrix.
    x, y = sorted(x), sorted(y, reverse=True)
    size = len(x) * len(y)

    def select(k):
        rows = [(v, 0, len(y)) for v in x]
        while True:
            mids = sorted((v - y[(l + h) // 2], h - l) for v, l, h in rows)
            half = sum(w for _, w in mids) // 2
            for pivot, w in mids:
                half -= w
                if half < 0:
                    break
            below = through = 0
            intervals = []
            for v, l, h in rows:

                def diff(t, v=v):
                    return v - t

                a = bisect_left(y, pivot, l, h, key=diff)
                b = bisect_right(y, pivot, a, h, key=diff)
                below += a - l
                through += b - l
                intervals.append((v, l, a, b, h))
            if k < below:
                rows = [(v, l, a) for v, l, a, b, h in intervals if a > l]
            elif k >= through:
                k -= through
                rows = [(v, b, h) for v, l, a, b, h in intervals if b < h]
            else:
                return pivot

    hi = select(size // 2)
    return hi if size % 2 else hi / 2 + select(size // 2 - 1) / 2


def mann_whitney(x, y, method="auto"):
    x, y = sample(x), sample(y)
    m, n = len(x), len(y)
    N = m + n
    r = ranks(x + y)
    u = sum(r[:m]) - m * (m + 1) / 2
    if exact(method, N <= 40):
        k = min(m, n)
        dp = [defaultdict(int) for _ in range(k + 1)]
        dp[0][0] = 1
        for i, v in enumerate(r):
            for j in range(min(i + 1, k), 0, -1):
                for s, c in dp[j - 1].items():
                    dp[j][s + int(2 * v)] += c
        observed = int(2 * sum(r[:m] if k == m else r[m:]))
        lo = sum(c for s, c in dp[k].items() if s <= observed)
        hi = sum(c for s, c in dp[k].items() if s >= observed)
        p = 2 * min(lo, hi) / comb(N, k)
    else:
        var = m * n / 12 * (N + 1 - ties(x + y) / (N * (N - 1)))
        p = normal(max(0, abs(u - m * n / 2) - 0.5) / sqrt(var)) if var else 1
    return result(u, p, delta=2 * u / (m * n) - 1, shift=shift(x, y))


def wilcoxon(x, y=None, method="auto"):
    if y is not None:
        x, y, _ = paired(x, y)
        x = [a - b for a, b in zip(x, y)]
    d = [v for v in sample(x) if v]
    r = ranks(list(map(abs, d)))
    t = sum(v for v, z in zip(r, d) if z > 0)
    w = min(t, sum(r) - t)
    if exact(method, len(d) <= 50):
        dp = [1] + [0] * int(2 * w)
        for v in r:
            a = int(2 * v)
            for j in range(len(dp) - 1, a - 1, -1):
                dp[j] += dp[j - a]
        p = 2 * sum(dp) / 2 ** len(d)
    else:
        p = normal((2 * w - sum(r)) / sqrt(sum(v * v for v in r))) if d else 1
    return result(w, p)


def ks(x, y, method="auto"):
    x, y = sample(x), sample(y)
    a, b = Counter(x), Counter(y)
    m, n = len(x), len(y)
    total = pos = bound = 0
    blocks = []
    for v in sorted(a.keys() | b.keys()):
        total += a[v] + b[v]
        pos += a[v]
        bound = max(bound, abs(pos * (m + n) - total * m))
        blocks.append(a[v] + b[v])
    d = bound / (m * n)
    if not bound:
        return result(0, 1)
    if exact(method, m + n <= 500):
        dp = {0: 1}
        total = 0
        for size in blocks:
            total += size
            new = defaultdict(int)
            for i, count in dp.items():
                for j in range(max(i, total - n), min(i + size, m) + 1):
                    if abs(j * (m + n) - total * m) < bound:
                        new[j] += count * comb(size, j - i)
            dp = new
        den = comb(m + n, m)
        p = (den - dp.get(m, 0)) / den
    else:
        from math import exp, pi, fsum

        z = d * sqrt(m * n / (m + n))
        p = (
            2 * fsum((-1) ** (i + 1) * exp(-2 * i * i * z * z) for i in range(1, 21))
            if z >= 1
            else 1
            - sqrt(2 * pi)
            / z
            * fsum(exp(-(((2 * i - 1) * pi / z) ** 2) / 8) for i in range(1, 21))
        )
    return result(d, p)
