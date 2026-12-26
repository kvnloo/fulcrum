"""Several looks at one study.

Molecules that have to be left out so that both sides of a contrast are sequenced to the same depth (fulcrum.depth) are left out at random, and what is found depends on which: a little by itself,
and a lot because populations react to every small change. So such a study is looked at several times, each time without other molecules, from the populations to the p-values. Reported is for
every cell what the looks find for the populations in which they have it, averaged; and as populations those of one look, each with the average over its cells.
"""

from __future__ import annotations

import numpy as np

from .expression import calibrated


def together(looks: list, what: str) -> tuple[np.ndarray, np.ndarray]:
    """What the looks found, for every cell and for every leaf of the last one. looks: (leaf of every cell, what was found about the leaves).

    A p-value is as much evidence as the average over all power calibrators says (expression.calibrated). If nothing changed, that has mean 1 in every look, and so has its average over the
    looks, however they depend on each other. Reported is the p-value that alone would be as much evidence. It is right if all looks agree, and too large if chance makes them differ (for four
    looks that have nothing in common .037 instead of .05). It would be too small for looks that contradict each other (up to .09); this rests on looks at the same donors and cells, each
    without other molecules, not doing so: what is found in one is more likely in the others. (To compare averages with those of the reference sets would not do: donors that leave no
    molecules out are the same in every look, so for some reference sets less is averaged out than for the study.)"""
    leaf, own = looks[-1][0], looks[-1][1][what]
    if len(looks) == 1:
        return own[leaf], own
    p = what.endswith("p")
    cells = sum((np.exp(calibrated(np.log(found[what]))) if p else found[what])[at] for at, found in looks) / len(looks)
    n = np.bincount(leaf, minlength=len(own))
    leaves = np.bincount(leaf, cells, len(own)) / np.maximum(n, 1)
    return (worth(cells), np.where(n > 0, worth(np.where(n > 0, leaves, 1.0)), own)) if p else (cells, np.where(n > 0, leaves, own))


def worth(evidence: np.ndarray) -> np.ndarray:
    """The p-value that is that much evidence."""
    evidence, at = np.unique(np.log(evidence), return_inverse=True)
    low, high = np.full(len(evidence), np.log(1e-300)), np.zeros(len(evidence))
    for _ in range(64):
        middle = (low + high) / 2
        more = calibrated(middle) >= evidence
        low, high = np.where(more, middle, low), np.where(more, high, middle)
    return np.exp(high - 1e-12 * (high < 0))[at]                     # looks that all give alpha do not give more, by rounding
