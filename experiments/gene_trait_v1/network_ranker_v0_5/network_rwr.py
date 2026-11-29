"""Positive-seed PPR and coverage-stratified fusion on the frozen gene universe."""

import numpy as np

from network_builder import LAYERS


def rwr(graph, seeds, config):
    alpha = config["alpha"]
    if not 0 < alpha < 1 or not len(seeds) or len(set(seeds)) != len(seeds):
        raise ValueError("Require distinct seeds and 0 < alpha < 1")
    start = np.zeros(len(graph.degree))
    start[list(seeds)] = 1 / len(seeds)
    dangling = graph.degree == 0
    p = start.copy()
    for iteration in range(1, config["max_iterations"] + 1):
        next_p = (alpha + (1 - alpha) * p[dangling].sum()) * start + (1 - alpha) * (graph.transition_t @ p)
        error = float(np.abs(next_p - p).sum())
        p = next_p
        if error <= config["l1_tolerance"]:
            break
    else:
        raise ArithmeticError(f"PPR did not converge after {iteration} iterations; L1={error}")
    if not np.isfinite(p).all() or (p < 0).any() or not np.isclose(p.sum(), 1, atol=1e-10, rtol=0):
        raise ArithmeticError("Invalid PPR probability mass")
    reachable = np.isin(graph.component, graph.component[list(seeds)]) & (graph.degree > 0)
    if (p[reachable] <= 0).any():
        raise ArithmeticError("A reachable non-isolated gene has no positive PPR mass")
    p[~reachable] = np.nan
    return p, iteration, error


def stratified(scores, reference, decimals=12):
    raw = np.column_stack([scores[k] for k in LAYERS])
    pct = np.full(raw.shape, np.nan)
    fitted_layers = {}
    for i, name in enumerate(LAYERS):
        values = raw[:, i]
        valid = np.isfinite(values)
        fitted = np.sort(values[reference & valid])
        fitted_layers[name] = {"size": int(fitted.size), "distinct": int(np.unique(fitted).size)}
        if fitted_layers[name]["distinct"] >= 2:
            pct[valid, i] = (np.searchsorted(fitted, values[valid], "left")
                             + np.searchsorted(fitted, values[valid], "right")) / (2 * len(fitted))
    available = np.isfinite(pct)
    n_available = available.sum(axis=1)
    fused = np.divide(np.nansum(pct, axis=1), n_available, out=np.full(len(raw), np.nan), where=n_available > 0)
    groups = np.sum(available * (1 << np.arange(len(LAYERS))), axis=1)
    return np.round(fused, decimals), groups, fitted_layers


def modalities(mask):
    return "|".join(name for i, name in enumerate(LAYERS) if mask & (1 << i)) or "none"
