#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ "$(uname -sm)" == "Darwin arm64" ]]
for file in README.md LICENSE docs/CODEBASE_LEDGER.md benchmarks/reference.c; do test -s "$file"; done
uv run python emitter.py
codesign --verify --strict target/nonpar.dylib
otool -tvV target/nonpar.dylib | grep -F 'fmla.2d'
[[ "$(otool -L target/nonpar.dylib | wc -l)" -eq 2 ]]
clang -std=c11 -O3 -Wall -Wextra -Werror -dynamiclib benchmarks/reference.c -o target/reference.dylib
uv run --with scipy --with scikit-posthocs --with pytest python -m pytest -q
uv run python -m nonpar fisher '{"table":[[1,9],[11,3]]}'
uv run --with scipy --with statsmodels python -m benchmarks.run
if [[ -d .github/workflows ]] && find .github/workflows -type f | grep -E '\.ya?ml$'; then exit 1; fi
if git ls-files | grep -E '(^|/)(\.status|\.prompt.txt|\.runner.sh|\.run.log|\.events.jsonl|\.last.md|.*\.DONE|target/|__pycache__/)'; then exit 1; fi
uv run python - <<'PYTHON'
from pathlib import Path
import re
for folder in ('nonpar','benchmarks','tests','docs'):
    for file in [*Path(folder).rglob('*'),Path('README.md'),Path('emitter.py')]:
        if file.suffix in ('.py','.c','.md') and re.search(r'TODO|FIXME|NotImplementedError|^\s*pass$|PLACEHOLDER',file.read_text(),re.M):
            raise SystemExit(f'Incomplete source in {file}')
PYTHON
git diff --check
git diff --cached --check
