# nonpar-silicon

Rank tests and exact conditional inference for Apple Silicon macOS. The Python API and JSON CLI use the standard library. A pure-Python emitter writes an arm64 Mach-O dylib directly, then signs it with the system `codesign -s -`. The dylib has no imported libraries.

## Run from a checkout

Use native arm64 Python 3.12 or newer. Run these commands at the repository root.

```sh
python3 emitter.py
python3 -m nonpar mann_whitney '{"x":[1,4,5,8],"y":[2,3,6,7,9]}'
echo '{"table":[[1,9],[11,3]]}' | python3 -m nonpar fisher
```

```python
from nonpar import mann_whitney, friedman

r = mann_whitney([1, 4, 5, 8], [2, 3, 6, 7, 9], method="exact")
print(r["statistic"], r["pvalue"], r["shift"])  # 8.0 0.7301587301587301 -1.0
blocks = [[2, 4, 3], [3, 3, 1], [1, 2, 4], [3, 4, 1]]
print(friedman(blocks, adjust="holm")["conover"])
```

Each CLI method accepts a JSON object with the same keyword arguments as its Python function. All results include `statistic` and `pvalue`. Post-hoc matrices follow input order, with ones on the diagonal. Use finite numeric samples. Table counts must be nonnegative integers.

## Methods and conventions

| Function | Statistic and inference |
|---|---|
| `mann_whitney(x, y)` | First-sample U = rank sum − m(m+1)/2. Subset DP on doubled midranks, or tie-adjusted normal variance with 0.5 continuity correction. `delta` = 2U/(mn) − 1. `shift` selects the median of xᵢ − yⱼ without storing all mn differences. |
| `wilcoxon(x, y=None)` | Drop zero differences, rank absolute differences, report the smaller signed rank sum. Sign-flip DP or tie-adjusted normal tail without continuity correction. |
| `kruskal(groups, adjust="holm")` | Tie-corrected H and chi-square tail. Pairwise `dunn` normal tests with Holm, `"bonferroni"` or no adjustment (`None`). |
| `friedman(rows, adjust=None)` | One block per row. Tie-corrected chi-square Q and `W` = Q/[n(k−1)]. `nemenyi` uses the infinite-df studentized range integrated over the normal minimum. `conover` uses residual rank variance and (n−1)(k−1) t degrees of freedom. Adjustment applies only to Conover. |
| `jonckheere(groups, alternative="increasing")` | Count cross-group wins plus half ties in supplied group order. Tie-block DP or tie-corrected normal score. Also accepts `"decreasing"` and `"two-sided"` (absolute distance from the null mean). |
| `ks(x, y)` | Maximum absolute empirical CDF gap. Exact lattice paths weighted by tie-block allocations, or limiting Kolmogorov tail. |
| `mcnemar(table)`, `cochran(rows)` | Smaller discordant cell and exact two-sided binomial p for a 2×2 table. Cochran's Q and chi-square tail for binary matched blocks with at least three treatments. |
| `kendall(x, y, variant="b")` | Knight merge-sort discordances after lexicographic sorting, O(n log n). Variants `"a"`, `"b"`, `"c"` share the tie-adjusted asymptotic score test. |
| `spearman(x, y)` | Pearson correlation of midranks, O(n log n), with two-sided t approximation. |
| `fisher(table)` | Fisher–Freeman–Halton for r×c tables. Returns observed table probability and the sum of fixed-margin probabilities no larger than observed. A Mehta–Patel network merges equivalent residual margins and prunes suffixes with integer path-weight bounds. |

Mann–Whitney, Wilcoxon, Jonckheere and KS accept `method="auto"`, `"exact"` or `"asymptotic"`. Auto uses exact inference through 40 pooled observations, 50 nonzero differences, 12 observations in at most six groups and 500 pooled observations, respectively. Mann–Whitney and Wilcoxon double the smaller inclusive tail, capped at one. A point mass gives p = 1, including all-tied U and all-zero differences. Undefined correlations and omnibus tests with zero rank variance raise `ValueError`.

## Measured performance

Seven runs per method on the same Apple M4. The [raw measurements](benchmarks/results.json) include versions, input SHA-256, every elapsed time and speedup ratios. The input comprises all 20,190 paired `mdvis` and `disea` observations from the RAND Health Insurance Experiment distributed with statsmodels. Medians are milliseconds per call, excluding interpreter startup and data import.

<!-- timings -->

| Statistic | nonpar | Python | SciPy | C -O3 | StataNow SE |
|---|---:|---:|---:|---:|---:|
| Kendall tau-b | 8.569 | 12.822 | 1.195 | 1.038 | 2039.000 |
| Spearman rho | 9.439 | 6.184 | 1.385 | 0.821 | 23.000 |

<!-- end timings -->

Python uses a Fenwick tree for tau-b and `statistics.correlation` for rho. SciPy and C receive contiguous arrays. The library receives lists and includes conversion and inference. C and the Python baselines compute coefficients only. Stata uses its command timer. C and SciPy were faster than the full library on both measured workloads.

## Scope and verification

Only the bottom-up inversion counter and two-lane NEON dot product run in the emitted dylib. Python handles ranking, distribution tails, dynamic programming and the contingency network. Exact counts use Python integers, with floating-point probabilities at the API boundary. Input ranks use binary64 comparisons. Round paired differences first when measurement precision determines ties. Large forced exact jobs and tables with many feasible margins can exhaust memory or Python recursion depth. No sampling fallback is applied.

Run `scripts/verify.sh` locally with uv, Apple command-line tools and native Python 3.12+. It rebuilds, verifies signing and linkage, runs the parity suite, compiles the C reference, and refreshes timings and the table above. StataNow SE is included when installed in the standard application directory. Verification dependencies are separate from runtime. See the [ledger](docs/CODEBASE_LEDGER.md) for checks and conventions.

MIT licensed.
