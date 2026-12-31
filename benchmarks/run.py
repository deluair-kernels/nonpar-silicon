import ctypes as ct
import hashlib
import json
import math
from pathlib import Path
import platform
import statistics
import subprocess
import time
from collections import Counter

import numpy as np
import scipy
from scipy import stats
import statsmodels
from statsmodels.datasets import randhie
import nonpar

RUNS = 7
target = Path("target")
data = randhie.load_pandas().data[["mdvis", "disea"]]
x, y = [np.ascontiguousarray(data[c], dtype=np.float64) for c in data]
a, b = x.tolist(), y.tolist()
n = len(a)
ref = ct.CDLL("target/reference.dylib").statistic
vec = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
ref.argtypes = [vec, vec, ct.c_size_t, ct.c_int]
ref.restype = ct.c_double


def untied(z):
    return math.comb(n, 2) - sum(math.comb(v, 2) for v in Counter(z).values())


def python_tau():
    # Count wins and losses against completed x groups with a Fenwick tree.
    import itertools

    ids = {v: i + 1 for i, v in enumerate(sorted(set(b)))}
    tree = [0] * (len(ids) + 1)

    def prefix(i):
        s = 0
        while i:
            s += tree[i]
            i -= i & -i
        return s

    score = seen = 0
    for _, group in itertools.groupby(sorted(zip(a, b)), key=lambda z: z[0]):
        row = [ids[v] for _, v in group]
        for i in row:
            score += prefix(i - 1) + prefix(i) - seen
        for i in row:
            seen += 1
            while i < len(tree):
                tree[i] += 1
                i += i & -i
    return score / math.sqrt(untied(a) * untied(b))


def stata():
    paths = list(Path("/Applications/StataNow").glob("*.app/Contents/MacOS/stata-se"))
    if not paths:
        return {}
    data.to_csv(target / "data.csv", index=False)
    lines = ["quietly import delimited data.csv, asdouble"]
    for i, (command, key) in enumerate([("ktau", "tau_b"), ("spearman", "rho")], 1):
        for _ in range(RUNS):
            lines.extend(
                [
                    "timer clear",
                    f"timer on {i}",
                    f"quietly {command} mdvis disea",
                    f"timer off {i}",
                    f"scalar answer = r({key})",
                    "quietly timer list",
                    f'display "RESULT {i} " %24.17g answer " " %18.12g r(t{i})',
                ]
            )
    (target / "bench.do").write_text("\n".join(lines + ["exit, clear", ""]))
    subprocess.run([paths[0], "-b", "do", "bench.do"], cwd=target, check=True)
    log = (target / "bench.log").read_text()
    out = {1: [], 2: []}
    for line in log.splitlines():
        if line.startswith("RESULT "):
            _, i, val, secs = line.split()
            out[int(i)].append((float(val), 1000 * float(secs)))
    if any(len(v) != RUNS for v in out.values()):
        raise RuntimeError("incomplete Stata run")
    return out


def timed(fn):
    t = time.perf_counter_ns()
    value = fn()
    return value, (time.perf_counter_ns() - t) / 1e6


def run():
    report = {
        "cpu": subprocess.check_output(
            ["sysctl", "-n", "machdep.cpu.brand_string"], text=True
        ).strip(),
        "macOS": platform.mac_ver()[0],
        "python": platform.python_version(),
        "scipy": scipy.__version__,
        "numpy": np.__version__,
        "statsmodels": statsmodels.__version__,
        "dataset": "randhie mdvis disea",
        "n": n,
        "runs": RUNS,
        "input_sha256": hashlib.sha256(x.tobytes() + y.tobytes()).hexdigest(),
        "results": {},
    }
    st = stata()
    if st:
        report["stata"] = next(
            line.split("StataNow ")[1].strip()
            for line in (target / "bench.log").read_text().splitlines()
            if "StataNow " in line
        )
    u, v = [2 * stats.rankdata(z) - n - 1 for z in (x, y)]
    for i, name in enumerate(["kendall", "spearman"], 1):
        funcs = {
            "nonpar": lambda name=name: getattr(nonpar, name)(a, b)["statistic"],
            "C": lambda i=i: ref(x, y, n, i - 1),
            "SciPy": (lambda: stats.kendalltau(x, y).statistic)
            if i == 1
            else (lambda: stats.spearmanr(x, y).statistic),
            "Python": python_tau
            if i == 1
            else lambda: statistics.correlation(a, b, method="ranked"),
        }
        measurements = {k: [timed(fn) for _ in range(RUNS)] for k, fn in funcs.items()}
        if st:
            measurements["Stata"] = st[i]
        scale = (
            math.sqrt(untied(a) * untied(b)) if i == 1 else math.sqrt((u @ u) * (v @ v))
        )
        value = measurements["C"][0][0]
        checksum = round(value * scale)
        for k, samples in measurements.items():
            for val, ms in samples:
                if (
                    abs(val - value) > 1e-10
                    or round(val * scale) != checksum
                    or ms <= 0
                ):
                    raise ArithmeticError((k, name, val, value, ms))
        times = {k: [ms for _, ms in samples] for k, samples in measurements.items()}
        med = {k: statistics.median(v) for k, v in times.items()}
        report["results"][name] = dict(
            statistic=value,
            integer_checksum=checksum,
            ms=times,
            median_ms=med,
            speedup={k: v / med["nonpar"] for k, v in med.items() if k != "nonpar"},
        )
        print(name, value, checksum, med, flush=True)
    path = Path("benchmarks/results.json")
    if path.exists():
        old = json.loads(path.read_text())
        if old["input_sha256"] != report["input_sha256"] or any(
            old["results"][k]["integer_checksum"] != v["integer_checksum"]
            for k, v in report["results"].items()
        ):
            raise ArithmeticError("checksum drift")
    readme = Path("README.md")
    before, tail = readme.read_text().split("<!-- timings -->")
    after = tail.split("<!-- end timings -->")[1]
    rows = [
        "| Statistic | nonpar | Python | SciPy | C -O3 | StataNow SE |\n|---|---:|---:|---:|---:|---:|"
    ]
    for name, label in (("kendall", "Kendall tau-b"), ("spearman", "Spearman rho")):
        med = report["results"][name]["median_ms"]
        cells = [
            f"{med[k]:.3f}" if k in med else "unavailable"
            for k in ("nonpar", "Python", "SciPy", "C", "Stata")
        ]
        rows.append("| " + " | ".join([label, *cells]) + " |")
    readme.write_text(
        before
        + "<!-- timings -->\n\n"
        + "\n".join(rows)
        + "\n\n<!-- end timings -->"
        + after
    )
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
