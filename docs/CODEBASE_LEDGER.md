# Codebase ledger

## 2026-12-30 | Apple M4, macOS arm64

- `emitter.py` packs Mach-O load commands, export trie and arm64 words. The native ABI is `int64_t inversions(int64_t *values, int64_t *scratch, size_t n)` and `double dot(const double *x, const double *y, size_t n)`. Both inversion buffers must be writable, disjoint and n elements long. Equal values merge from the left. NEON handles pairs with a scalar odd tail.
- `nonpar/core.py` binds the dylib and implements midranks, Kendall normalizations, Spearman and distribution tails. Lexicographic ordering prevents within-x ties from contributing inversions.
- `nonpar/rank.py` keeps exact rank sums integral by doubling midranks. KS checks strictly interior paths at complete tie blocks, then takes the complement. Shift selection discards portions of sorted difference rows by weighted median pivot.
- `nonpar/groups.py` implements independent and blocked omnibus tests, multiple comparisons and binary paired tests. Holm probabilities are monotone in sorted raw p-values.
- `nonpar/network.py` uses row multinomial weights with a common column multinomial denominator. Residual column permutations retain their multiplicities. Inclusive tail comparisons use integer division. Jonckheere retains group order.
- `nonpar/__main__.py` exposes the public function list as JSON commands. Generated binaries and Stata logs stay under ignored `target/`.

## Verification receipts

Local pytest passed 14 cases. SciPy and scikit-posthocs check statistics and tails with absolute tolerance 1e-10. Tests also exhaust small permutations, enumerate fixed-margin tables, exercise native power-of-two boundaries and compare shift selection to explicit differences. The large tied reference uses 20,001 pairs. The all-tied Mann–Whitney asymptotic branch returns the point-mass probability one even where SciPy returns NaN.

`benchmarks/run.py` compares the public API with Python, SciPy, `benchmarks/reference.c` and locally available StataNow SE. Every run must recover exactly 26,585,196 concordant minus discordant pairs and 533,598,295,767 for the centered, doubled rank cross-product on RAND HIE. The benchmark also checks the previous input digest and integer checksums before replacing [results](../benchmarks/results.json). The C comparison covers the two correlation workloads only.

`scripts/verify.sh` is the local release gate. It checks Mach-O signing, dependency count and NEON disassembly, builds C with warnings as errors, runs tests and CLI, regenerates measurements, and checks source completeness, workflow absence, runner exclusions and whitespace.
