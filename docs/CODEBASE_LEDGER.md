# Codebase ledger

## 2026-12-31 | Apple M4, Darwin arm64

### Architecture and contracts

- `emitter.py` packs the arm64 Mach-O image, export trie and hand-encoded bottom-up inversion counter. It takes only relocation-free text from `kernels.s`, assembled by Apple clang. No linked runtime or native package is required. The build needs clang, nm and codesign. All five exports are leaf functions.
- `inversions(int64_t *values, int64_t *scratch, size_t n)` requires disjoint writable buffers of n elements. Signed less-than-or-equal takes the left value. The input can be overwritten. `dot(double *a, double *b, size_t n)` accepts zero length. Eight independent NEON accumulators reduce 16 doubles per iteration, with pair and scalar tails.
- `order`, `midranks` and `gather` are internal. Call through `nonpar/core.py` with nonempty finite binary64 vectors. Stable byte passes normalize signed zero and skip invariant bytes. The buffers use 32-bit indices. Sort y first, then stably sort x on that permutation for Knight's algorithm. Joint ties are counted while gathering doubled centered y ranks. Spearman uses one dot product and obtains both norms from tie counts. Above the signed cubic-moment bound the third moment is recomputed with Python integers.
- `nonpar/files.py` reads headered CSV or JSON records including gzip streams. Only selected fields determine complete cases. Groups follow first appearance, including the sign of the rank shift. The CLI also accepts JSON keyword objects. The direct array API rejects nonfinite values. Correlations reject constant margins.
- `nonpar/rank.py` uses the shorter tail of the Gaussian binomial for untied exact U. Tied allocations carry binomial multiplicities. The smaller sample can be the second, which reverses one-sided tails. Shift selection operates on implicit sorted difference rows. Wilcoxon conditions on zeros and randomizes only nonzero signs. KS checks strictly interior paths at complete tie blocks.
- `nonpar/groups.py` applies monotone Holm or Bonferroni adjustment to Dunn and optionally Conover. Nemenyi integrates the infinite-df range distribution. McNemar defaults to exact binomial inference.
- `nonpar/network.py` removes zero margins. A two-by-two table uses adjacent integer hypergeometric weights. The general network merges residual column permutations while retaining their multiplicities. Inclusive tail cutoffs use integer division. Jonckheere processes ordered value blocks with the supplied group order.

### Verification receipts

- Existing local suite covers native tails, rank statistics and distributions, post-hoc comparisons, exact permutations and rectangular networks. Additional local checks covered 4,080 untied U tail comparisons for group sizes 1 through 8, every untied Kendall permutation for sizes 2 through 6, and all 255 nonempty two-by-two tables with cell counts from 0 through 3.
- SciPy permutation checks covered both one-sided directions, two-sided tails, asymmetric tied groups and Wilcoxon zero conventions. Native checks included signed zero, tiny values, nonfinite rejection and vector boundaries through 1,023. A JSON record check retained 48 of 50 SIPP records after marking two fields missing and located the first omission in strict mode.
- [Manifest](../data/MANIFEST.md) records the SIPP source comparison and the Treasury staff curve extraction. The SIPP effects are recomputed against SciPy and the explicit difference matrix. The compressed curve data must retain its decompressed digest as well as its file digest.
- [Measurements](../benchmarks/results.json) cover two rank correlations plus the isolated dot reduction. Each correlation uses seven fresh launches per engine. `benchmarks/engines.py` runs Stata and R. `benchmarks/run.py` joins those receipts by input digest, measures Python and clang, validates every run, and produces the README tables. Results supersede the earlier RAND HIE compute-only measurements.
- `scripts/verify.sh` checks signing, linkage, NEON instructions, stack access, the warning-clean reference build, pytest, CLI calls, live coefficients, measurements, source hashes, tracked files and whitespace. Use `--refresh` to replace measurements. The normal check preserves benchmark history.

The 2026-12-31 run recorded 168 samples. The maximum absolute coefficient discrepancy was 2.22e-16. Nonpar had the lowest compute medians for both correlations on both files. The standalone C executable had the lowest wall medians for those calls. On GSW, the isolated dot batch took 16.4820 ms for nonpar and 16.4422 ms for clang. The reduction alone shows no consistent speed advantage.

### Known limitations

- **Moderate, 2026-12-31.** Forced exact jobs can use large amounts of memory. The fixed-margin network has recursive suffix bounds. There is no implicit sampling fallback.
- **Moderate, 2026-12-31.** The paired bootstrap assumes independent rows. Shared dates in the curve workload violate this assumption. The SIPP comparisons are descriptive and unweighted.
- **Low, 2026-12-31.** Input ties use binary64 equality. Extremely small floating-point tail probabilities can underflow. Timing varies with machine load. The benchmark does not establish speed for the exact network or other unmeasured tests.
