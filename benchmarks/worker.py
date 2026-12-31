"""One CSV import and one timed call in a fresh Python process."""

import sys
import time
from pathlib import Path

file, x, y, method, engine = sys.argv[1:]
if engine == "nonpar" or method == "dot":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import nonpar
    from nonpar.files import load_columns

    (a, b), _, _ = load_columns(file, [x, y], missing="raise")
    if method == "dot":
        import ctypes

        from nonpar.core import _rank_pair, lib

        n, a, b, _, _ = _rank_pair(a, b, False)
        dot = lib.dot
        if engine == "clang":
            dot = ctypes.CDLL("./reference.dylib").dot
            dot.argtypes = lib.dot.argtypes
            dot.restype = lib.dot.restype
        start = time.perf_counter_ns()
        for _ in range(1024):
            value = dot(a, b, n)
    else:
        fn = getattr(nonpar, method)
        start = time.perf_counter_ns()
        value = fn(a, b)["statistic"]
else:
    import numpy as np
    from scipy import stats

    with open(file) as f:
        header = f.readline().strip().split(",")
    a, b = np.loadtxt(
        file,
        skiprows=1,
        delimiter=",",
        usecols=[header.index(x), header.index(y)],
        unpack=True,
    ).copy()
    fn = stats.kendalltau if method == "kendall" else stats.spearmanr
    start = time.perf_counter_ns()
    value = fn(a, b).statistic
elapsed = time.perf_counter_ns() - start
print("MEASURE", float(value), elapsed / 1e9, len(a))
