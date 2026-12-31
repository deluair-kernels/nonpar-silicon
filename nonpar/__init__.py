from .core import bootstrap, kendall, spearman
from .groups import cochran, friedman, kruskal, mcnemar
from .network import fisher, jonckheere
from .rank import ks, mann_whitney, wilcoxon

__all__ = [
    "bootstrap",
    "cochran",
    "fisher",
    "friedman",
    "jonckheere",
    "kendall",
    "kruskal",
    "ks",
    "mann_whitney",
    "mcnemar",
    "spearman",
    "wilcoxon",
]

from .files import analyze_file as analyze_file
