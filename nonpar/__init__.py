from .core import kendall, spearman
from .groups import kruskal, friedman, mcnemar, cochran
from .rank import mann_whitney, wilcoxon, ks
from .network import fisher, jonckheere

__all__ = [
    "kendall",
    "spearman",
    "kruskal",
    "friedman",
    "mcnemar",
    "cochran",
    "mann_whitney",
    "wilcoxon",
    "ks",
    "fisher",
    "jonckheere",
]
