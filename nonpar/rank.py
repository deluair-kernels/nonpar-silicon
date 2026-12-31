from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from math import comb, erfc, isfinite, sqrt

from .core import normal, paired, ranks, result, sample, ties


def exact(method, small):
    if method not in ("auto", "exact", "asymptotic"):
        raise ValueError("invalid method")
    return method == "exact" or method == "auto" and small


def shift(x, y):
    # Select from sorted rows of the implicit pairwise difference matrix.
    if len(x) > len(y):
        return -shift(y, x)
    x, y = sorted(x), sorted(y, reverse=True)
    if not isfinite(x[0] - y[0]) or not isfinite(x[-1] - y[-1]):
        raise OverflowError("difference outside binary64 range")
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


def _tail(lower, upper, den, alternative):
    if alternative == "greater":
        return upper / den
    if alternative == "less":
        return lower / den
    return min(den, 2 * min(lower, upper)) / den


def _normal_tail(diff, se, correction, alternative):
    if not se:
        return 1.0
    if alternative == "two-sided":
        return normal(max(0, abs(diff) - correction) / se)
    directed = diff if alternative == "greater" else -diff
    return erfc((directed - correction) / (sqrt(2) * se)) / 2


def _options(alternative, correction):
    if alternative not in ("less", "greater", "two-sided") or not isinstance(
        correction, bool
    ):
        raise ValueError("invalid alternative or continuity correction")


def _untied_u(m, n, u, alternative):
    # Coefficients of the Gaussian binomial, truncated at the nearer tail.
    # Descending subtraction multiplies by 1-q^(large+i). Ascending
    # addition divides the result by 1-q^i without another work vector.
    large, small = max(m, n), min(m, n)
    limit = int(min(u, m * n - u))
    dp = [1] + [0] * limit
    for i in range(1, min(small, limit) + 1):
        for j in range(limit, large + i - 1, -1):
            dp[j] -= dp[j - large - i]
        for j in range(i, limit + 1):
            dp[j] += dp[j - i]
    den = comb(m + n, small)
    lo = sum(dp)
    hi = den - lo + dp[-1]
    if 2 * u > m * n:
        lo, hi = hi, lo
    return _tail(lo, hi, den, alternative)


def mann_whitney(x, y, method="auto", alternative="two-sided", correction=True):
    _options(alternative, correction)
    x, y = sample(x), sample(y)
    m, n = len(x), len(y)
    N = m + n
    r = ranks(x + y)
    u = sum(r[:m]) - m * (m + 1) / 2
    tie_mass = ties(x + y)
    se = sqrt(m * n * (N**3 - N - tie_mass) / (12 * N * (N - 1)))
    use_exact = exact(method, N <= 40)
    if not se:
        p = 1.0
    elif use_exact and not tie_mass:
        p = _untied_u(m, n, u, alternative)
    elif use_exact:
        k = min(m, n)
        dp = [defaultdict(int) for _ in range(k + 1)]
        dp[0][0] = 1
        seen = 0
        # Each equal-rank block has binomially many label allocations.
        for v, size in Counter(r).items():
            for j in range(min(seen, k - 1), -1, -1):
                for take in range(1, min(k - j, size) + 1):
                    factor = comb(size, take)
                    offset = int(2 * v) * take
                    dst = dp[j + take]
                    for total, c in dp[j].items():
                        dst[total + offset] += c * factor
            seen += size
        observed = int(2 * sum(r[:m] if k == m else r[m:]))
        lo = sum(c for s, c in dp[k].items() if s <= observed)
        hi = sum(c for s, c in dp[k].items() if s >= observed)
        if k != m:
            lo, hi = hi, lo
        p = _tail(lo, hi, comb(N, k), alternative)
    else:
        p = _normal_tail(u - m * n / 2, se, 0.5 * correction, alternative)
    return result(
        u,
        p,
        delta=2 * u / (m * n) - 1,
        shift=shift(x, y),
        null_se=se,
        method="exact" if use_exact else "asymptotic",
    )


def wilcoxon(
    x,
    y=None,
    method="auto",
    alternative="two-sided",
    zero_method="wilcox",
    correction=False,
):
    _options(alternative, correction)
    if zero_method not in ("wilcox", "pratt", "zsplit"):
        raise ValueError("invalid zero convention")
    if y is not None:
        x, y, _ = paired(x, y)
        x = [a - b for a, b in zip(x, y)]
    x = sample(x)
    zeros = x.count(0)
    d = [v for v in x if v]
    offset = 0 if zero_method == "wilcox" else zeros
    split = zeros * (zeros + 1) / 4 if zero_method == "zsplit" else 0
    r = [v + offset for v in ranks(list(map(abs, d)))]
    pos = sum(v for v, z in zip(r, d) if z > 0)
    neg = sum(r) - pos
    w = min(pos, neg)
    use_exact = exact(method, len(d) <= 50)
    # Only nonzero differences have random signs, also under zsplit.
    se = sqrt(sum(v * v for v in r)) / 2
    if use_exact:
        dp = [1] + [0] * int(2 * w)
        for v in r:
            a = int(2 * v)
            for j in range(len(dp) - 1, a - 1, -1):
                dp[j] += dp[j - a]
        den = 1 << len(d)
        lo = sum(dp)
        hi = den - lo + dp[-1]
        if pos > neg:
            lo, hi = hi, lo
        p = _tail(lo, hi, den, alternative)
    else:
        p = _normal_tail((pos - neg) / 2, se, 0.5 * correction, alternative)
    return result(
        (w if alternative == "two-sided" else pos) + split,
        p,
        positive=pos + split,
        negative=neg + split,
        zeros=zeros,
        null_se=se,
        method="exact" if use_exact else "asymptotic",
    )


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
    use_exact = exact(method, m + n <= 500)
    if not bound:
        return result(0, 1)
    if use_exact:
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
        from math import exp, fsum, pi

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
