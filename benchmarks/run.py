"""Collect process measurements or audit the checked-in benchmark report."""

import json
import math
import platform
import statistics
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import scipy
from scipy import stats

import nonpar
from nonpar.files import load_columns

from .engines import CASES, RUNS, TARGET, R, digest, measure, prepare

REPORT = Path("benchmarks/results.json")
README = Path("README.md")
ENGINES = ("nonpar", "clang", "SciPy", "R", "Stata")
METHODS = ("kendall", "spearman", "dot")
TOL = 1e-10


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def output(*cmd):
    return subprocess.check_output(cmd, text=True, stderr=subprocess.STDOUT).strip()


def environment():
    log = (TARGET / "bench_stata.log").read_text()
    version = next(
        l.split("StataNow ")[1].strip() for l in log.splitlines() if "StataNow " in l
    )
    require("SE" in log and version == "19.5", "Stata edition/version")
    return {
        "utc": datetime.now(UTC).isoformat(),
        "cpu": output("sysctl", "-n", "machdep.cpu.brand_string"),
        "cores": int(output("sysctl", "-n", "hw.ncpu")),
        "ram_bytes": int(output("sysctl", "-n", "hw.memsize")),
        "os": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "R": output(R, "--version"),
        "StataNow SE": version,
        "clang": output("clang", "--version").splitlines()[0],
        "flags": "-std=c11 -O3 -mcpu=native",
        "dylib_bytes": (TARGET / "nonpar.dylib").stat().st_size,
    }


def survey():
    path = Path("data", CASES["sipp"][0])
    (wealth, eligible), _, _ = load_columns(path, ["net_tfa", "e401"])
    a, b = [np.asarray(wealth)[np.asarray(eligible) == g] for g in (0, 1)]
    r = nonpar.mann_whitney(a, b)
    ref = stats.mannwhitneyu(a, b, method="asymptotic")
    require(
        r["statistic"] == ref.statistic
        and math.isclose(r["pvalue"], ref.pvalue, rel_tol=TOL),
        "rank sum",
    )
    diff = np.subtract.outer(a, b)
    require(
        r["shift"] == np.median(diff, overwrite_input=True)
        and abs(r["delta"] - np.sign(diff).mean()) < TOL,
        "effects",
    )
    return {
        "n": [len(a), len(b)],
        "median_usd": [float(np.median(g)) for g in (a, b)],
        **r,
    }


def reference(name, info):
    (x, y), _, _ = load_columns(
        TARGET / (name + ".csv"), [info["x"], info["y"]], missing="raise"
    )
    n = len(x)
    u, v = [(2 * stats.rankdata(z) - n - 1).astype(np.int64) for z in (x, y)]
    dot = int(u @ v)
    rho = dot / math.sqrt(int(u @ u) * int(v @ v))
    tau = float(stats.kendalltau(x, y).statistic)
    require(
        abs(nonpar.spearman(x, y)["statistic"] - rho) <= TOL
        and abs(nonpar.kendall(x, y)["statistic"] - tau) <= TOL,
        "live parity",
    )
    return {"kendall": tau, "spearman": rho, "dot": dot}


def table(report):
    r = report["survey"]
    lines = [
        "| 401(k) eligibility | Records | Median net financial assets (USD) |",
        "|---|---:|---:|",
    ]
    for label, n, med in zip(("Ineligible", "Eligible"), r["n"], r["median_usd"]):
        lines.append(f"| {label} | {n:,} | {med:,.2f} |")
    lines.extend(
        [
            "",
            f"Ineligible minus eligible gives U = {r['statistic']:,.0f}, Cliff’s δ = {r['delta']:.6f} and a Hodges–Lehmann shift of {r['shift']:,.0f} USD. The tie-corrected two-sided p-value is {r['pvalue']:.5g}.",
            "",
            "| Data | Pairs | Kendall τ-b | Spearman ρ |",
            "|---|---:|---:|---:|",
        ]
    )
    for name, case in report["cases"].items():
        ref = case["reference"]
        lines.append(
            f"| {name.upper()} | {case['input']['n']:,} | {ref['kendall']:.12f} | {ref['spearman']:.12f} |"
        )
    lines.extend(
        [
            "",
            "### Same-host timings",
            "",
            f"{report['host']['cpu']}, {RUNS} fresh processes per cell. Median milliseconds for compute and wall time. Error is the largest absolute difference across runs.",
            "",
            "| Data | Task | Engine | Compute | Wall | Max error |",
            "|---|---|---|---:|---:|---:|",
        ]
    )
    for name, case in report["cases"].items():
        for method, results in case["results"].items():
            for engine, m in results.items():
                lines.append(
                    f"| {name.upper()} | {method} | {engine} | {m['compute_ms']:.4f} | {m['wall_ms']:.4f} | {m['max_error']:.3g} |"
                )
    return "\n".join(lines)


def run(refresh):
    old = {} if refresh else json.loads(REPORT.read_text())
    report = {
        "host": environment() if refresh else old["host"],
        "source_sha256": {
            str(p): digest(p)
            for p in [
                Path("emitter.py"),
                Path("kernels.s"),
                *sorted(Path("nonpar").glob("*.py")),
                *sorted(Path("benchmarks").glob("*.py")),
                Path("benchmarks/reference.c"),
                Path("benchmarks/bench.R"),
                Path("benchmarks/bench_stata.do"),
            ]
        },
        "runs": RUNS,
        "tolerance": TOL,
        "dot_repetitions": 1024,
        "survey": survey(),
        "cases": {},
    }
    for name in CASES:
        info = prepare(name)
        manifest = Path("data/MANIFEST.md").read_text()
        require(
            info["sha256"] in manifest and info["csv_sha256"] in manifest,
            "input digest",
        )
        ref = reference(name, info)
        results = {}
        for method in METHODS:
            results[method] = {}
            if not refresh and method != "dot":
                line = output(
                    str(TARGET / "reference"),
                    str(TARGET / (name + ".csv")),
                    info["x"],
                    info["y"],
                    method,
                )
                _, value, _, n = line.split()
                require(
                    abs(float(value) - ref[method]) <= TOL and int(n) == info["n"],
                    "C replay",
                )
            for engine in ENGINES[:2] if method == "dot" else ENGINES:
                if not refresh:
                    m = old["cases"][name]["results"][method][engine]
                elif engine in ("Stata", "R"):
                    cached = json.loads(
                        (TARGET / f"{name}-{method}-{engine}.json").read_text()
                    )
                    require(info == cached["input"], "external input drift")
                    m = cached["result"]
                else:
                    m = measure(engine, name, method, info)
                samples = m["samples"]
                require(
                    len(samples) == RUNS
                    and all(
                        0 < s["compute_ms"] <= s["wall_ms"]
                        and math.isfinite(s["wall_ms"])
                        and math.isfinite(s["value"])
                        for s in samples
                    ),
                    "invalid sample",
                )
                for key in ("compute_ms", "wall_ms"):
                    require(
                        m[key] == statistics.median(s[key] for s in samples), "median"
                    )
                err = max(abs(s["value"] - ref[method]) for s in samples)
                require(err <= TOL, (name, method, engine, err))
                results[method][engine] = {**m, "max_error": err}
        report["cases"][name] = {"input": info, "reference": ref, "results": results}
    before, rest = README.read_text().split("<!-- timings -->")
    after = rest.split("<!-- end timings -->")[1]
    doc = (
        before
        + "<!-- timings -->\n\n"
        + table(report)
        + "\n\n<!-- end timings -->"
        + after
    )
    if refresh:
        REPORT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        README.write_text(doc)
    else:
        require(report == old and doc == README.read_text(), "report or README drift")
    print(
        "Verified source hashes, survey effects, live coefficients, medians and parity."
    )


if __name__ == "__main__":
    run("--refresh" in sys.argv)
