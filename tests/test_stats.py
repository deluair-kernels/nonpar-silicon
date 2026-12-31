from itertools import combinations
import math
import numpy as np
import pytest
import scipy.stats as s
import scikit_posthocs as sp
import nonpar as p


def check(r, ref):
    np.testing.assert_allclose(
        [r["statistic"], r["pvalue"]], ref[:2], rtol=0, atol=1e-10
    )


def test_exact():
    a, b = [1, 4, 5, 8], [2, 3, 6, 7, 9]
    r = p.mann_whitney(a, b)
    check(r, s.mannwhitneyu(a, b, method="exact"))
    d = np.subtract.outer(a, b)
    assert r["shift"] == np.median(d) and r["delta"] == pytest.approx(np.sign(d).mean())
    check(p.wilcoxon([1, -2, 3, 4, -5]), s.wilcoxon([1, -2, 3, 4, -5], method="exact"))
    check(p.ks(a, b), s.ks_2samp(a, b, method="exact"))
    x = [1, 1, 2, 2, 3, 4]
    ranks = s.rankdata(x)
    for fn in [p.ks, p.mann_whitney]:

        def score(i):
            if fn == p.ks:
                return s.ks_2samp(np.array(x)[i], np.delete(x, i)).statistic
            return abs(sum(ranks[i]) - 7)

        assert fn(x[:2], x[2:])["pvalue"] == pytest.approx(
            np.mean(
                [score(list(i)) >= score([0, 1]) for i in combinations(range(6), 2)]
            )
        )
    check(
        p.wilcoxon([0, 1, -1, -2, 2, 2]),
        s.wilcoxon([0, 1, -1, -2, 2, 2], method=s.PermutationMethod()),
    )


def test_large():
    x, y = np.random.default_rng(42).integers(0, 97, (2, 20001))
    for v in "bc":
        check(
            p.kendall(x, y, variant=v),
            s.kendalltau(x, y, variant=v, method="asymptotic"),
        )
    check(p.spearman(x, y), s.spearmanr(x, y))
    check(p.mann_whitney(x, y), s.mannwhitneyu(x, y))
    check(p.wilcoxon(x, y), s.wilcoxon(x, y, method="asymptotic"))
    assert p.kendall([3, 1, 1], [2, 3, 1], variant="a")["statistic"] == 0


def test_posthoc():
    a = np.random.default_rng(91).integers(0, 8, (32, 4))
    for adj in ["holm", "bonferroni"]:
        r = p.kruskal(a.T, adjust=adj)
        check(r, s.kruskal(*a.T))
        np.testing.assert_allclose(
            r["dunn"], sp.posthoc_dunn(list(a.T), p_adjust=adj), rtol=0, atol=1e-10
        )
    r = p.friedman(a)
    check(r, s.friedmanchisquare(*a.T))
    assert r["W"] == pytest.approx(r["statistic"] / 96)
    for name, fn in [
        ("nemenyi", sp.posthoc_nemenyi_friedman),
        ("conover", sp.posthoc_conover_friedman),
    ]:
        np.testing.assert_allclose(r[name], fn(a), rtol=0, atol=1e-10)


def test_other():
    assert p.mcnemar([[5, 1], [7, 3]])["pvalue"] == s.binomtest(1, 8).pvalue
    check(p.cochran([[1, 0, 0], [1, 1, 0], [0, 1, 0]]), (8 / 3, s.chi2.sf(8 / 3, 2)))
    assert p.jonckheere([[1, 2], [3, 4], [5, 6]], method="exact")[
        "pvalue"
    ] == pytest.approx(1 / 90)
    for t in [[[1, 9], [11, 3]], [[1, 2, 3], [3, 1, 0], [0, 1, 2]]]:
        a = np.array(t)
        if a.size == 4:
            expected = s.fisher_exact(a).pvalue
        else:
            dist = s.random_table(a.sum(1), a.sum(0))
            expected = sum(
                dist.pmf(z) for z in tables(a) if dist.pmf(z) <= dist.pmf(a) + 1e-14
            )
        assert p.fisher(t)["pvalue"] == pytest.approx(expected, abs=1e-12)


def tables(a):
    for x in np.ndindex(*(list(a.sum(0)[:2] + 1) * 2)):
        z = np.zeros_like(a)
        z[:2, :2] = np.reshape(x, (2, 2))
        z[:2, 2] = a.sum(1)[:2] - z[:2].sum(1)
        z[2] = a.sum(0) - z.sum(0)
        if z.min() >= 0:
            yield z


@pytest.mark.parametrize(
    "fn,args",
    [
        (p.fisher, ([[1, -1], [1, 1]],)),
        (p.spearman, ([1, 1, 1], [2, 3, 4])),
        (p.ks, ([math.nan], [1])),
        (p.wilcoxon, ([1], [2, 3])),
    ],
)
def test_invalid(fn, args):
    with pytest.raises(ValueError):
        fn(*args)


def test_rank_selection_and_native_tails():
    from nonpar.core import lib, ct

    rng = np.random.default_rng(2026)
    for n in [1, 2, 3, 7, 8, 9, 31, 32, 33, 100]:
        x = rng.integers(-8, 9, n).tolist()
        y = rng.integers(-8, 9, n).tolist()
        buf = ct.c_int64 * n
        assert lib.inversions(buf(*x), buf(), n) == sum(
            a > b for a, b in combinations(x, 2)
        )
        vec = ct.c_double * n
        assert lib.dot(vec(*x), vec(*y), n) == sum(a * b for a, b in zip(x, y))
        for b in (y, y[:1], y[:4]):
            assert p.mann_whitney(x, b)["shift"] == np.median(np.subtract.outer(x, b))


def test_ordered_ties():
    from itertools import permutations

    x = [1, 1, 2, 4, 3, 5]

    def score(z):
        return sum(
            (z[j] > z[i]) + 0.5 * (z[j] == z[i])
            for i, j in combinations(range(6), 2)
            if i // 2 != j // 2
        )

    scores = np.array(list(map(score, permutations(x))))
    for alt, mask in [
        ("increasing", scores >= score(x)),
        ("decreasing", scores <= score(x)),
        ("two-sided", abs(scores - 6) >= abs(score(x) - 6)),
    ]:
        g = [x[:2], x[2:4], x[4:]]
        check(p.jonckheere(g, alt, "exact"), (score(x), mask.mean()))
        ref = s.kendalltau(
            [0, 0, 1, 1, 2, 2],
            x,
            alternative={"increasing": "greater", "decreasing": "less"}.get(alt, alt),
            method="asymptotic",
        )
        check(p.jonckheere(g, alt, "asymptotic"), (score(x), ref.pvalue))


def test_distribution_tails():
    from nonpar.core import student, chi

    for df in (1, 2, 3, 12, 99, 1001, 20188):
        for t in (0.01, 0.5, 1.7, 3, 6, 15, 100):
            assert abs(student(t, df) - 2 * s.t.sf(t, df)) < 1e-10
            assert abs(chi(t, df) - s.chi2.sf(t, df)) < 1e-10
    a, b = [1, 2, 2, 3], [2, 3, 5, 6, 7]
    d = s.ks_2samp(a, b).statistic
    check(p.ks(a, b, method="asymptotic"), (d, s.kstwobign.sf(d * math.sqrt(20 / 9))))


def test_network_permutations():
    for a in (
        [[2, 0, 1], [1, 3, 2]],
        [[0, 1, 1], [2, 1, 2], [1, 2, 1]],
        [[2, 1, 0], [1, 0, 2], [0, 3, 1]],
    ):
        a = np.asarray(a)
        r = p.fisher(a)
        assert r == p.fisher(a.T[::-1])
        dist = s.random_table(a.sum(1), a.sum(0))
        if len(a) == 3:
            exact = sum(
                dist.pmf(z) for z in tables(a) if dist.pmf(z) <= dist.pmf(a) + 1e-14
            )
            check(r, (dist.pmf(a), exact))


def test_asymmetric_and_degenerate():
    for a, b in [([1, 1, 1, 2, 3], [1, 2]), ([1, 3], [2, 2, 2, 4]), ([1, 1], [1, 1])]:
        ref = s.mannwhitneyu(a, b, method=s.PermutationMethod())
        check(p.mann_whitney(a, b), ref)
        check(
            p.mann_whitney(a, b, "asymptotic"),
            s.mannwhitneyu(a, b, method="asymptotic") if a != b else (2, 1),
        )
    check(p.wilcoxon([0, 0]), (0, 1))
    check(p.mcnemar([[1, 0], [0, 2]]), (0, 1))
    check(p.fisher([[0, 0, 0], [1, 3, 2]]), (1, 1))
    check(p.ks([1, 2], [2, 1]), (0, 1))
    a = np.array([[1, 2, 3], [1, 2, 3], [1, 2, 3]])
    r = p.friedman(a)
    assert r["W"] == 1 and r["conover"][0][1] == 0


def test_rectangular_network():
    table = np.array([[2, 0, 1, 3], [1, 3, 2, 0]])
    cols = table.sum(0)
    dist = s.random_table(table.sum(1), cols)
    prob = dist.pmf(table)
    expected = 0
    for row in np.ndindex(*list(cols + 1)):
        if sum(row) == sum(table[0]):
            mass = dist.pmf([row, cols - row])
            if mass <= prob + 1e-14:
                expected += mass
    check(p.fisher(table), (prob, expected))
