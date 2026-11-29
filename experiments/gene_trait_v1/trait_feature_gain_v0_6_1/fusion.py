"""Fixed equal percentiles for a complete modality set."""

import numpy as np


def fuse(arrays, reference, decimals):
    available = np.logical_and.reduce([np.isfinite(a) for a in arrays])
    fit = available & reference
    out = np.full(len(reference), np.nan)
    if fit.sum() < 2 or any(np.unique(a[fit]).size < 2 for a in arrays):
        return out, int(fit.sum())
    transformed = []
    for values in arrays:
        dist = np.sort(values[fit])
        query = values[available]
        transformed.append((np.searchsorted(dist, query, "left") + np.searchsorted(dist, query, "right")) / (2 * len(dist)))
    out[available] = np.round(np.mean(transformed, axis=0), decimals)
    return out, int(fit.sum())
