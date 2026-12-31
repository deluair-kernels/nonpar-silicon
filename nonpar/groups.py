from functools import lru_cache
from itertools import combinations
from math import erfc, exp, fsum, pi, sqrt

from .core import chi, normal, ranks, result, sample, student, ties
from .network import counts


def matrix(k, fn, adjust=None):
    if adjust not in (None, "holm", "bonferroni"):
        raise ValueError("invalid adjustment")
    pairs = sorted((fn(i, j), i, j) for i, j in combinations(range(k), 2))
    out = [[1.0] * k for _ in range(k)]
    last = 0
    for idx, (p, i, j) in enumerate(pairs):
        if adjust == "holm":
            last = p = max(last, p * (len(pairs) - idx))
        elif adjust == "bonferroni":
            p *= len(pairs)
        out[i][j] = out[j][i] = min(1.0, p)
    return out


def kruskal(groups, adjust="holm"):
    groups = list(map(sample, groups))
    k = len(groups)
    if k < 2:
        raise ValueError("need multiple groups")
    x = [v for g in groups for v in g]
    n = len(x)
    r = ranks(x)
    sizes = list(map(len, groups))
    var = (n * (n + 1) - ties(x) / (n - 1)) / 12
    if not var:
        raise ValueError("all observations identical")
    means = []
    pos = 0
    for size in sizes:
        means.append(sum(r[pos : pos + size]) / size)
        pos += size
    h = sum(t * (v - (n + 1) / 2) ** 2 for v, t in zip(means, sizes)) / var

    def dunn(i, j):
        return normal((means[i] - means[j]) / sqrt(var * (1 / sizes[i] + 1 / sizes[j])))

    return result(h, chi(h, k - 1), dunn=matrix(k, dunn, adjust))


def rectangular(rows):
    a = list(map(sample, rows))
    if len(a) < 2 or len(a[0]) < 3 or any(len(row) != len(a[0]) for row in a):
        raise ValueError("need rectangular blocks with at least three treatments")
    return a, len(a), len(a[0])


def friedman(rows, adjust=None):
    a, n, k = rectangular(rows)
    r = list(map(ranks, a))
    sums = list(map(sum, zip(*r)))
    ss = sum((v - (k + 1) / 2) ** 2 for row in r for v in row)
    if not ss:
        raise ValueError("all blocks tied")
    q = (k - 1) * sum((v - n * (k + 1) / 2) ** 2 for v in sums) / ss
    df = (n - 1) * (k - 1)
    var = 2 * (n * sum(v * v for row in r for v in row) - sum(v * v for v in sums)) / df

    def conover(i, j):
        delta = abs(sums[i] - sums[j])
        return student(delta / sqrt(var), df) if var else float(delta == 0)

    @lru_cache(None)
    def range_sf(delta):
        if not delta:
            return 1.0
        width = delta / sqrt(n * k * (k + 1) / 12)

        # Integrate the normal range CDF over the minimum, Simpson rule.
        def density(z):
            mass = (erfc(z / sqrt(2)) - erfc((z + width) / sqrt(2))) / 2
            return k * exp(-z * z / 2) / sqrt(2 * pi) * mass ** (k - 1)

        cdf = (
            fsum((4 if j % 2 else 2) * density(j / 64) for j in range(-640, 641)) / 192
        )
        return max(0.0, 1 - cdf)

    return result(
        q,
        chi(q, k - 1),
        W=q / (n * (k - 1)),
        nemenyi=matrix(k, lambda i, j: range_sf(abs(sums[i] - sums[j]))),
        conover=matrix(k, conover, adjust),
    )


def mcnemar(table, method="exact", correction=True):
    if not isinstance(correction, bool):
        raise TypeError("expected boolean correction")
    a = counts(table)
    if len(a) != 2 or len(a[0]) != 2:
        raise ValueError("need 2 by 2 table")
    b, c = a[0][1], a[1][0]
    n = b + c
    t = min(b, c)
    if method == "asymptotic":
        q = max(0, abs(b - c) - int(correction)) ** 2 / n if n else 0
        return result(q, chi(q, 1), discordant=n)
    if method != "exact":
        raise ValueError("expected exact or asymptotic")
    term = total = 1
    for j in range(1, t + 1):
        term = term * (n - j + 1) // j
        total += term
    return result(t, 2 * total / 2**n)


def cochran(rows):
    a, _n, k = rectangular(rows)
    if any(v not in (0, 1) for row in a for v in row):
        raise ValueError("need binary observations")
    r = list(map(sum, a))
    den = k * sum(r) - sum(t * t for t in r)
    if not den:
        raise ValueError("no discordance")
    q = (k - 1) * (k * sum(sum(c) ** 2 for c in zip(*a)) - sum(r) ** 2) / den
    return result(q, chi(q, k - 1))
