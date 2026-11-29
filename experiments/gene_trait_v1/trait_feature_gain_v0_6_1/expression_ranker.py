"""Fixed complete-case expression prototypes for separately scaled sources."""

import numpy as np


class ExpressionRanker:
    def __init__(self, matrix, reference):
        if np.isinf(matrix).any() or (matrix[np.isfinite(matrix)] < 0).any():
            raise ValueError("Expression must be nonnegative and finite or missing")
        self.matrix = np.log2(matrix + 1)
        self.available = np.isfinite(self.matrix).all(axis=1)
        values = self.matrix[self.available & reference]
        self.scale = np.std(values, axis=0, ddof=1) if len(values) >= 2 else np.full(matrix.shape[1], np.nan)
        self.valid_scale = bool(np.isfinite(self.scale).all() and (self.scale > 0).all())

    def score(self, seeds):
        observed = seeds[self.available[seeds]]
        output = np.full(len(self.matrix), np.nan)
        if self.valid_scale and len(observed):
            center = np.median(self.matrix[observed], axis=0)
            delta = (self.matrix[self.available] - center) / self.scale
            output[self.available] = 1 / (1 + np.sqrt(np.mean(delta * delta, axis=1)))
        return output, len(observed)
