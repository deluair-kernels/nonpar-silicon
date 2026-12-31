# nonpar-silicon

Rank tests and conditional permutation inference for Apple Silicon macOS. The Python API and CLI require only the standard library at runtime. The build uses Apple’s assembler for the hand-written ARM64 and NEON routines. Python emits the merge counter, packs the Mach-O image and signs it with `codesign -s -`. The dylib imports no libraries.

## Run from a checkout

Use native arm64 Python 3.12+ and Apple command-line tools. Run from the repository root.

```sh
python3 emitter.py
python3 -m nonpar mann_whitney --file data/sipp1991_401k.csv --columns net_tfa --by e401
python3 -m nonpar bootstrap '{"resamples":999,"seed":1991}' --file data/sipp1991_401k.csv --columns inc net_tfa
python3 -m nonpar kendall --file data/gsw.csv.gz --columns zero forward
echo '{"table":[[1,9],[11,3]]}' | python3 -m nonpar fisher
```

```python
from nonpar import analyze_file, wilcoxon

estimate = analyze_file("spearman", "data/sipp1991_401k.csv", ["inc", "net_tfa"])
print(estimate["statistic"], estimate["records"])
print(wilcoxon([0, 2, -2, 3], zero_method="pratt", alternative="greater"))
```

Pass JSON keyword arguments inline, on stdin or via `--file arguments.json`. With `--columns`, the file contains CSV with a header or a JSON array of objects. Both record formats support gzip. Selected fields use complete cases. Blank, dot, NA, N/A, NaN and null are missing. `records` counts retained and omitted rows. Use `--missing raise` to reject omissions. Malformed numbers and infinities fail. Direct array arguments must be finite.

For independent samples use one response and `--by` for groups in first appearance order, or supply one complete column per group. Order matters for signs and Jonckheere alternatives. Select one column per treatment for blocked tests and one column per count category for contingency tables. Counts must be nonnegative integers. Every test returns `statistic` and `pvalue`. Post-hoc matrices follow the input order and have ones on the diagonal.

## Methods and conventions

| Function | Statistic and inference |
|---|---|
| `mann_whitney(x, y)` | First-sample U = rank sum − m(m+1)/2. Truncated Gaussian binomial for untied exact U, binomial block counts on doubled midranks for ties, or tie-adjusted normal variance with 0.5 continuity correction. `delta` = 2U/(mn) − 1. `shift` selects the median of xᵢ − yⱼ without storing all mn differences. |
| `wilcoxon(x, y=None)` | Rank absolute differences. The default drops zeros. Pratt ranks zeros and excludes their contribution. Zsplit divides their rank mass equally. Sign-flip DP or tie-adjusted normal tail without continuity correction. |
| `kruskal(groups, adjust="holm")` | Tie-corrected H and chi-square tail. Pairwise `dunn` normal tests with Holm, `"bonferroni"` or no adjustment (`None`). |
| `friedman(rows, adjust=None)` | One block per row. Tie-corrected chi-square Q and `W` = Q/[n(k−1)]. `nemenyi` uses the infinite-df studentized range integrated over the normal minimum. `conover` uses residual rank variance and (n−1)(k−1) t degrees of freedom. Adjustment applies only to Conover. |
| `jonckheere(groups, alternative="increasing")` | Count cross-group wins plus half ties in supplied group order. Tie-block DP or tie-corrected normal score. Also accepts `"decreasing"` and `"two-sided"` (absolute distance from the null mean). |
| `ks(x, y)` | Maximum absolute empirical CDF gap. Exact lattice paths weighted by tie-block allocations, or limiting Kolmogorov tail. |
| `mcnemar(table)`, `cochran(rows)` | Smaller discordant cell and exact two-sided binomial p for a 2×2 table. McNemar also supports a corrected or uncorrected asymptotic chi-square. Cochran's Q and chi-square tail for binary matched blocks with at least three treatments. |
| `kendall(x, y, variant="b")` | Knight merge-sort discordances after lexicographic sorting, O(n log n). Variants `"a"`, `"b"`, `"c"` share the tie-adjusted asymptotic score test. For untied pairs, `method="exact"` uses the inversion distribution. |
| `spearman(x, y)` | Pearson correlation of midranks, O(n log n), with two-sided t approximation. |
| `bootstrap(x, y)` | Paired percentile interval and sample standard error for `method="spearman"` or `"kendall"`. The p-value remains analytic. Constant resamples raise an error. |
| `fisher(table)` | Fisher–Freeman–Halton for r×c tables. Returns observed table probability and the sum of fixed-margin probabilities no larger than observed. A Mehta–Patel network merges equivalent residual margins and prunes suffixes with integer path-weight bounds. |

Mann–Whitney, Wilcoxon, Jonckheere and KS accept `method="auto"`, `"exact"` or `"asymptotic"`. Auto uses exact inference through 40 pooled observations, 50 nonzero differences, 12 observations in at most six groups and 500 pooled observations, respectively. Mann–Whitney and Wilcoxon double the smaller inclusive tail, capped at one. A point mass gives p = 1, including all-tied U and all-zero differences. Undefined correlations and omnibus tests with zero rank variance raise `ValueError`.

For U and signed ranks choose `alternative="two-sided"`, `"less"` or `"greater"` and toggle `correction`. Both report the null standard deviation. Wilcoxon accepts `zero_method="wilcox"`, `"pratt"` or `"zsplit"`. It reports the smaller sum for two-sided tests and the positive sum otherwise. Only nonzero signs vary under the null, including for zsplit.

## Empirical results

The [data manifest](data/MANIFEST.md) identifies the extracts and checksums. SIPP compares net financial assets by eligibility for a 401(k) in 1991. The shift is the median of all cross-group differences. The correlations pair income with net financial assets. These unweighted associations cannot identify an effect of eligibility.

The larger workload pairs a zero-coupon yield with the instantaneous forward rate at the same date and maturity in the Federal Reserve staff curve estimates. The pairs share dates and underlying curves. Use these coefficients for computational comparison only.

<!-- timings -->

| 401(k) eligibility | Records | Median net financial assets (USD) |
|---|---:|---:|
| Ineligible | 6,233 | 145.00 |
| Eligible | 3,682 | 9,122.50 |

Ineligible minus eligible gives U = 7,442,943, Cliff’s δ = -0.351375 and a Hodges–Lehmann shift of -7,215 USD. The tie-corrected two-sided p-value is 1.561e-188.

| Data | Pairs | Kendall τ-b | Spearman ρ |
|---|---:|---:|---:|
| SIPP | 9,915 | 0.288323135541 | 0.419130049315 |
| GSW | 114,394 | 0.873093528075 | 0.974201819460 |

### Same-host timings

Apple M4, 7 fresh processes per cell. Median milliseconds for compute and wall time. Error is the largest absolute difference across runs.

| Data | Task | Engine | Compute | Wall | Max error |
|---|---|---|---:|---:|---:|
| SIPP | kendall | nonpar | 0.9658 | 31.3424 | 5.55e-17 |
| SIPP | kendall | clang | 1.6800 | 5.6985 | 5.55e-17 |
| SIPP | kendall | SciPy | 1.6762 | 414.9427 | 0 |
| SIPP | kendall | R | 426.0000 | 528.3598 | 5.55e-17 |
| SIPP | kendall | Stata | 427.0000 | 1258.5128 | 5.55e-17 |
| SIPP | spearman | nonpar | 0.6714 | 30.4071 | 0 |
| SIPP | spearman | clang | 1.1858 | 5.2924 | 0 |
| SIPP | spearman | SciPy | 1.7428 | 406.9643 | 5.55e-17 |
| SIPP | spearman | R | 2.0000 | 106.4949 | 0 |
| SIPP | spearman | Stata | 22.0000 | 873.2677 | 5.55e-17 |
| SIPP | dot | nonpar | 1.6603 | 31.8254 | 0 |
| SIPP | dot | clang | 1.6684 | 32.4863 | 0 |
| GSW | kendall | nonpar | 8.6223 | 105.0251 | 2.22e-16 |
| GSW | kendall | clang | 21.8798 | 36.6543 | 2.22e-16 |
| GSW | kendall | SciPy | 17.6509 | 434.9797 | 0 |
| GSW | kendall | R | 57353.0000 | 57530.9980 | 2.22e-16 |
| GSW | kendall | Stata | 55417.0000 | 56301.8527 | 2.22e-16 |
| GSW | spearman | nonpar | 5.0475 | 103.3420 | 0 |
| GSW | spearman | clang | 15.5368 | 30.3657 | 0 |
| GSW | spearman | SciPy | 16.7243 | 428.1330 | 2.22e-16 |
| GSW | spearman | R | 18.0000 | 171.0368 | 2.22e-16 |
| GSW | spearman | Stata | 315.0000 | 1242.0175 | 2.22e-16 |
| GSW | dot | nonpar | 16.4820 | 118.5360 | 0 |
| GSW | dot | clang | 16.4422 | 119.8054 | 0 |

<!-- end timings -->

### Reading the comparison

On both inputs, nonpar had the shortest correlation compute times and the standalone C executable finished first by wall time. The isolated dot timings overlap across runs. The full correlation results reflect sorting, tie handling and the reduction together.

[Raw results](benchmarks/results.json) contain the host, versions, input hashes and every run. Each engine reads the same uncompressed CSV. Wall time starts before process launch and ends after exit. Compute time covers a single call on loaded columns, including sorting, tie handling and any inference returned by the command. Stata uses `timer on 1` and `timer off 1` around `ktau` or `spearman`. R uses elapsed process time around `cor`. Python uses SciPy or the public nonpar API on contiguous doubles. R and the independent clang reference compute coefficients only. The C implementation uses comparison sorting and recursive merges. The nonpar implementation uses stable byte-wise radix sorting and a bottom-up merge.

The separate dot rows time a batch of 1,024 cross-products of the same doubled, centered midranks. Both workers use the same Python loader and ctypes calling convention. Wall time includes rank preparation. The C baseline uses NEON intrinsics compiled with `clang -O3 -mcpu=native`. Kendall errors use SciPy as reference. Spearman and dot errors use integer products of SciPy midranks. The absolute tolerance is 1e-10. These timings cover the correlation routines only. No IBM SPSS executable was benchmarked.

## Limits and verification

The native routines sort finite binary64 values, group ties, gather joint ranks, count inversions and reduce the rank product. Dynamic programs, the fixed-margin network and distribution tails run in Python. Integer enumeration avoids probability rounding during tail selection. Final floating-point tails may underflow to zero. Exact jobs can exhaust memory or recursion depth. Round paired differences to the measurement resolution before testing. The bootstrap assumes independent sampling units. There is no complex survey design correction or regression model.

`./scripts/verify.sh` rebuilds both implementations, inspects signing, imports and disassembly, runs the existing parity suite, recomputes the empirical statistics and checks the saved measurements and README. `./scripts/verify.sh --refresh` also runs the complete local timing campaign and rewrites the tables. Set `BENCH_PYTHON` to a Python with NumPy and SciPy (default `/tmp/sota-venv/bin/python`), `RSCRIPT` to Rscript and `STATA` to StataNow 19.5 SE if installed outside the benchmark paths. Verification uses uv for the test environment. See the [ledger](docs/CODEBASE_LEDGER.md).

MIT licensed code.
