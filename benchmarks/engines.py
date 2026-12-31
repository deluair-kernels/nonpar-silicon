"""Fresh process timings. Each engine reads the same uncompressed file."""

import gzip
import hashlib
import json
import math
import os
import shutil
import statistics
import subprocess
import time
from pathlib import Path

PY = os.getenv("BENCH_PYTHON", "/tmp/sota-venv/bin/python")
R = os.getenv("RSCRIPT", "/opt/homebrew/bin/Rscript")
STATA = os.getenv("STATA", "/Applications/StataNow/StataSE.app/Contents/MacOS/stata-se")
CASES = {
    "sipp": ("sipp1991_401k.csv", "inc", "net_tfa"),
    "gsw": ("gsw.csv.gz", "zero", "forward"),
}
RUNS = 7
TARGET = Path("target")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(name):
    fn, x, y = CASES[name]
    path = Path("data", fn)
    raw = (
        gzip.decompress(path.read_bytes()) if fn.endswith(".gz") else path.read_bytes()
    )
    dest = TARGET / (name + ".csv")
    dest.write_bytes(raw)
    shutil.copyfile("benchmarks/bench_stata.do", TARGET / "bench_stata.do")
    return {
        "source": fn,
        "sha256": digest(path),
        "csv_sha256": digest(dest),
        "n": raw.count(b"\n") - 1,
        "x": x,
        "y": y,
    }


def measure(engine, name, method, info):
    file = name + ".csv"
    xy = [info["x"], info["y"]]
    log = TARGET / "bench_stata.log"
    if engine == "Stata":
        cmd = [
            STATA,
            "-b",
            "do",
            "bench_stata.do",
            file,
            *xy,
            *(["ktau", "tau_b"] if method == "kendall" else ["spearman", "rho"]),
        ]
    elif engine == "R":
        cmd = [R, "--vanilla", "../benchmarks/bench.R", file, *xy, method]
    elif engine == "clang" and method != "dot":
        cmd = ["./reference", file, *xy, method]
    else:
        cmd = [PY, "../benchmarks/worker.py", file, *xy, method, engine]
    samples = []
    for _ in range(RUNS):
        if engine == "Stata":
            log.unlink(missing_ok=True)
        start = time.perf_counter_ns()
        proc = subprocess.run(
            cmd, cwd=TARGET, stdout=subprocess.PIPE, text=True, check=True
        )
        wall = (time.perf_counter_ns() - start) / 1e6
        output = log.read_text() if engine == "Stata" else proc.stdout
        rows = [s.split() for s in output.splitlines() if s.startswith("MEASURE ")]
        if len(rows) != 1:
            raise ValueError((cmd, output[-500:]))
        _, value, secs, n = rows[0]
        ms = float(secs) * 1000
        if int(n) != info["n"] or not math.isfinite(float(value)) or not 0 < ms <= wall:
            raise ValueError((cmd, rows, wall))
        samples.append({"value": float(value), "compute_ms": ms, "wall_ms": wall})
    result = dict(
        samples=samples,
        **{
            k: statistics.median(s[k] for s in samples)
            for k in ("compute_ms", "wall_ms")
        },
    )
    print(
        name,
        method,
        engine,
        result["compute_ms"],
        result["wall_ms"],
        samples[0]["value"],
        flush=True,
    )
    return result


if __name__ == "__main__":
    for name in ("gsw", "sipp"):
        info = prepare(name)
        for method in ("kendall", "spearman"):
            for engine in ("Stata", "R"):
                result = measure(engine, name, method, info)
                Path(TARGET, f"{name}-{method}-{engine}.json").write_text(
                    json.dumps({"input": info, "result": result})
                )
