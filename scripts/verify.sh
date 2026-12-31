#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ "$(uname -sm)" == "Darwin arm64" ]]
for file in README.md LICENSE docs/CODEBASE_LEDGER.md data/MANIFEST.md benchmarks/reference.c; do
    test -s "$file"
done
uv run python emitter.py
codesign --verify --strict target/nonpar.dylib
otool -tvV target/nonpar.dylib > target/disassembly.txt
for op in fmla fmul fadd; do grep -Fq "$op.2d" target/disassembly.txt; done
if grep -E '\[sp|[[:space:]](bl|blr)[[:space:]]' target/disassembly.txt; then exit 1; fi
[[ "$(otool -L target/nonpar.dylib | wc -l)" -eq 2 ]]
flags=(-std=c11 -O3 -mcpu=native -Wall -Wextra -Werror)
clang "${flags[@]}" -dynamiclib benchmarks/reference.c -o target/reference.dylib
clang "${flags[@]}" -DBENCH_MAIN benchmarks/reference.c -o target/reference
uv run --with scipy --with scikit-posthocs --with pytest python -m pytest -q
uv run python -m nonpar fisher '{"table":[[1,9],[11,3]]}'
uv run python -m nonpar spearman --file data/gsw.csv.gz --columns zero forward
uv run python -m nonpar mann_whitney --file data/sipp1991_401k.csv --columns net_tfa --by e401
python_bench="${BENCH_PYTHON:-/tmp/sota-venv/bin/python}"
if [[ "${1:-}" == "--refresh" ]]; then
    "$python_bench" -m benchmarks.engines
    "$python_bench" -m benchmarks.run --refresh
elif [[ $# -gt 0 ]]; then
    echo 'usage: ./scripts/verify.sh [--refresh]' >&2
    exit 2
fi
if [[ -x "$python_bench" ]]; then
    "$python_bench" -m benchmarks.run
else
    uv run --with scipy python -m benchmarks.run
fi
if [[ -d .github/workflows ]] && find .github/workflows -type f | grep -E '\.ya?ml$'; then exit 1; fi
if git ls-files | grep -E '(^|/)(\.status|\.prompt\.txt|\.runner\.sh|\.run\.log|\.events\.jsonl|\.last\.md|.*\.(DONE|log|dta)|target/|__pycache__/)'; then exit 1; fi
for item in .status .prompt.txt .runner.sh .run.log .events.jsonl .last.md test.DONE target/test __pycache__/test test.log test.dta; do
    git check-ignore -q --no-index "$item"
done
uv run python - <<'PYTHON'
from pathlib import Path
import re
import subprocess
for item in subprocess.check_output(["git","ls-files","-z"]).decode().split("\0"):
    if item and Path(item).stat().st_size>3_000_000:
        raise SystemExit(f"Oversize tracked file {item}")
files = [Path("README.md"), Path("emitter.py"), Path("kernels.s")]
for folder in ("nonpar","benchmarks","docs","data","tests"):
    files.extend(Path(folder).rglob("*"))
for file in files:
    if file.suffix in (".py",".c",".md",".R",".do",".s") and re.search(
        r"TODO|FIXME|NotImplementedError|^\s*pass$|PLACEHOLDER",file.read_text(),re.M
    ):
        raise SystemExit(f"Incomplete source in {file}")
PYTHON
git diff --check
git diff --cached --check
