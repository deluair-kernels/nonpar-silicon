import ctypes as ct
from array import array
from collections import Counter
from math import erfc, exp, fsum, isfinite, lgamma, log, log1p, pi, sqrt
from pathlib import Path

lib = ct.CDLL(str(Path(__file__).resolve().parents[1] / "target/nonpar.dylib"))
for fn, scalar in [(lib.dot, ct.c_double), (lib.inversions, ct.c_int64)]:
    fn.argtypes = [ct.POINTER(scalar), ct.POINTER(scalar), ct.c_size_t]
    fn.restype = scalar


double = ct.POINTER(ct.c_double)
indices = ct.POINTER(ct.c_uint32)
wide = ct.POINTER(ct.c_int64)
lib.order.argtypes = [double, indices, indices, ct.c_size_t, indices, wide, ct.c_int]
lib.order.restype = ct.c_int
lib.midranks.argtypes = [double, indices, double, ct.c_size_t, wide]
lib.midranks.restype = None
lib.gather.argtypes = [double, indices, double, ct.c_size_t, wide]
lib.gather.restype = ct.c_int64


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
    if not isfinite(stat) or not isfinite(p):
        raise ArithmeticError("nonfinite test result")
    return dict(statistic=stat, pvalue=min(1.0, max(0.0, p)), **kw)


def normal(z):
    return erfc(abs(z) / sqrt(2))


def student(t, df):
    # Two-sided t tail via the regularized incomplete beta continued fraction.
    if not t:
        return 1.0
    a, b = df / 2, 0.5
    y = t * t / (df + t * t)
    x = df / (df + t * t)
    if not x:
        return 0.0
    if not y:
        return 1.0
    norm = (
        lgamma(a + b) - lgamma(a)
        if a < 500
        else 0.5 * log(a) - 1 / (8 * a) + 1 / (192 * a**3)
    )
    factor = exp(
        norm - 0.5 * log(pi) + a * (log1p(-y) if y < 0.5 else log(x)) + b * log(y)
    )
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


def _buffer(values):
    try:
        view = memoryview(values)
        if (
            view.format == "d"
            and view.ndim == 1
            and view.c_contiguous
            and not view.readonly
        ):
            return (ct.c_double * len(view)).from_buffer(view)
    except TypeError:
        view = None
    data = array("d", map(float, values))
    return (ct.c_double * len(data)).from_buffer(data)


def _rank_pair(x, y, knight):
    x, y = _buffer(x), _buffer(y)
    n = len(x)
    if n != len(y) or n < (2 if knight else 3) or n >= 2**32:
        raise ValueError("invalid number of pairs")
    idx = ct.c_uint32 * n
    vec = ct.c_double * n
    order, tmp, hist, keys = idx(), idx(), (ct.c_uint32 * 256)(), (ct.c_int64 * n)()

    def rank(z, init):
        out = vec()
        counts = (ct.c_int64 * 3)()
        if lib.order(z, order, tmp, n, hist, keys, init):
            raise ValueError("expected finite sample")
        lib.midranks(z, order, out, n, counts)
        two, three, k = counts
        if k < 2:
            raise ValueError("constant variable")
        if n >= 2**21:
            three = sum(t * (t - 1) * (t - 2) for t in Counter(z).values())
        return out, (two // 2, three, 2 * three + 9 * two, k)

    yr, my = rank(y, 1)
    xr, mx = rank(x, int(not knight))
    if knight:
        joint = lib.gather(x, order, yr, n, keys)
        inv = lib.inversions(keys, ct.cast(xr, wide), n)
        return n, mx, my, joint, inv

    # Sum of squared doubled midranks from the tie factorial moments.
    def norm(moments):
        pairs, third, _, _ = moments
        return (n**3 - n - third - 6 * pairs) // 3

    return n, xr, yr, norm(mx), norm(my)


def spearman(x, y):
    n, a, b, xx, yy = _rank_pair(x, y, False)
    den = sqrt(xx * yy)
    r = max(-1.0, min(1.0, lib.dot(a, b, n) / den))
    return result(
        r,
        0 if abs(r) == 1 else student(r * sqrt((n - 2) / ((1 - r) * (1 + r))), n - 2),
        n=n,
    )


def _inversion_tail(n, inv):
    # Inserting the jth distinct observation adds 0,...,j-1 inversions.
    # Use a running window and symmetry to retain only the nearer tail.
    from math import factorial

    limit = min(inv, n * (n - 1) // 2 - inv)
    dp = [1] + [0] * limit
    for j in range(2, n + 1):
        row = []
        window = 0
        for i, count in enumerate(dp):
            window += count
            if i >= j:
                window -= dp[i - j]
            row.append(window)
        dp = row
    return min(1.0, 2 * sum(dp) / factorial(n))


def kendall(x, y, variant="b", method="asymptotic"):
    if method not in ("exact", "asymptotic"):
        raise ValueError("expected exact or asymptotic")

    if variant not in ("a", "b", "c"):
        raise ValueError("invalid variant")
    n, (a, u, v, kx), (b, w, h, ky), joint, inv = _rank_pair(x, y, True)
    if method == "exact" and (a or b):
        raise ValueError("exact Kendall requires untied observations")
    m = n * (n - 1)
    score = m // 2 - a - b + joint - 2 * inv
    k = min(kx, ky)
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
    return result(
        score / den,
        _inversion_tail(n, inv) if method == "exact" else normal(score / sqrt(var)),
        n=n,
        score=score,
        discordant=inv,
        ties_x=a,
        ties_y=b,
        joint_ties=joint,
        score_se=sqrt(var),
    )


def bootstrap(
    x, y, *, method="spearman", resamples=999, confidence=0.95, seed=0, **options
):
    """Paired, observation-level percentile interval for a rank correlation."""
    from random import Random
    from statistics import stdev

    if method not in ("spearman", "kendall") or resamples < 2 or not 0 < confidence < 1:
        raise ValueError("invalid bootstrap settings")
    x, y, n = paired(x, y)
    fn = spearman if method == "spearman" else kendall
    answer = fn(x, y, **options)
    rng = Random(seed)
    draws = []
    for _ in range(resamples):
        idx = rng.choices(range(n), k=n)
        a = [x[i] for i in idx]
        b = [y[i] for i in idx]
        if min(a) == max(a) or min(b) == max(b):
            raise ValueError("undefined correlation in constant bootstrap replicate")
        draws.append(fn(a, b, **options)["statistic"])
    draws.sort()

    def quantile(p):
        pos = (resamples - 1) * p
        i = int(pos)
        return draws[i] + (pos - i) * (draws[min(i + 1, resamples - 1)] - draws[i])

    alpha = (1 - confidence) / 2
    return dict(
        answer,
        se=stdev(draws),
        interval=[quantile(alpha), quantile(1 - alpha)],
        confidence=confidence,
        resamples=resamples,
        seed=seed,
    )
