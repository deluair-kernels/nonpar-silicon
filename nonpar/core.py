from collections import Counter
from math import erfc, sqrt, exp, log, lgamma, log1p, pi, isfinite, fsum
from pathlib import Path
import ctypes as ct

lib = ct.CDLL(str(Path(__file__).resolve().parents[1] / "target/nonpar.dylib"))
for fn, scalar in [(lib.dot, ct.c_double), (lib.inversions, ct.c_int64)]:
    fn.argtypes = [ct.POINTER(scalar), ct.POINTER(scalar), ct.c_size_t]
    fn.restype = scalar


def sample(x):
    x = list(map(float, x))
    if not x or not all(map(isfinite, x)):
        raise ValueError("expected finite, nonempty sample")
    return x


def paired(x, y):
    x, y = sample(x), sample(y)
    if len(x) != len(y):
        raise ValueError("unequal lengths")
    return x, y, len(x)


def ranks(x):
    order = sorted(range(len(x)), key=x.__getitem__)
    r = [0.0] * len(x)
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and x[order[j]] == x[order[i]]:
            j += 1
        for k in range(i, j):
            r[order[k]] = (i + 1 + j) / 2
        i = j
    return r


def ties(x):
    return sum(t**3 - t for t in Counter(x).values())


def result(stat, p, **kw):
    return dict(statistic=stat, pvalue=min(1.0, max(0.0, p)), **kw)


def normal(z):
    return erfc(abs(z) / sqrt(2))


def student(t, df):
    # Two-sided t tail via the regularized incomplete beta continued fraction.
    if not t:
        return 1.0
    a, b = df / 2, 0.5
    y = t * t / (df + t * t)
    if y >= 1:
        return 0.0
    x = 1 - y
    norm = (
        lgamma(a + b) - lgamma(a)
        if a < 500
        else 0.5 * log(a) - 1 / (8 * a) + 1 / (192 * a**3)
    )
    factor = exp(norm - 0.5 * log(pi) + a * log1p(-y) + b * log(y))
    flip = x > (a + 1) / (a + b + 2)
    if flip:
        a, b, x = b, a, y

    def safe(v):
        return v if abs(v) > 1e-290 else 1e-290

    c = 1.0
    h = d = 1 / safe(1 - (a + b) * x / (a + 1))
    for m in range(1, 10001):
        z = a + 2 * m
        for v in [
            m * (b - m) * x / ((z - 1) * z),
            -(a + m) * (a + b + m) * x / (z * (z + 1)),
        ]:
            d = 1 / safe(1 + v * d)
            c = safe(1 + v / c)
            h *= c * d
        if abs(c * d - 1) < 2e-15:
            p = factor * h / a
            return 1 - p if flip else p
    raise ArithmeticError("beta convergence")


def chi(q, df):
    if q <= 0:
        return 1.0
    x = q / 2
    return (erfc(sqrt(x)) if df % 2 else exp(-x)) + fsum(
        exp(i / 2 * log(x) - x - lgamma(i / 2 + 1))
        for i in range(1 if df % 2 else 2, df, 2)
    )


def spearman(x, y):
    x, y, n = paired(x, y)
    if n < 3:
        raise ValueError("need three pairs")
    vec = ct.c_double * n
    a, b = [vec(*(v - (n + 1) / 2 for v in ranks(z))) for z in (x, y)]
    den = sqrt(lib.dot(a, a, n) * lib.dot(b, b, n))
    if not den:
        raise ValueError("constant variable")
    r = max(-1.0, min(1.0, lib.dot(a, b, n) / den))
    return result(
        r, 0 if abs(r) == 1 else student(r * sqrt((n - 2) / (1 - r * r)), n - 2)
    )


def kendall(x, y, variant="b"):
    x, y, n = paired(x, y)
    if n < 2 or variant not in ("a", "b", "c"):
        raise ValueError("invalid length or variant")
    pairs = sorted(zip(x, y))
    ids = {v: i for i, v in enumerate(sorted(set(y)))}
    buf = ct.c_int64 * n
    inv = lib.inversions(buf(*(ids[v] for _, v in pairs)), buf(), n)

    def moments(z):
        counts = Counter(z).values()
        return (
            sum(t * (t - 1) // 2 for t in counts),
            sum(t * (t - 1) * (t - 2) for t in counts),
            sum(t * (t - 1) * (2 * t + 5) for t in counts),
        )

    a, u, v = moments(x)
    b, w, h = moments(y)
    m = n * (n - 1)
    score = m // 2 - a - b + moments(pairs)[0] - 2 * inv
    k = min(len(ids), len(set(x)))
    if k < 2:
        raise ValueError("constant variable")
    den = {
        "a": m / 2,
        "b": sqrt((m // 2 - a) * (m // 2 - b)),
        "c": n * n * (k - 1) / (2 * k),
    }[variant]
    var = (
        (m * (2 * n + 5) - v - h) / 18
        + 2 * a * b / m
        + (u * w / (9 * m * (n - 2)) if n > 2 else 0)
    )
    return result(score / den, normal(score / sqrt(var)))
