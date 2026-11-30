"""Native input loader for the existing SD implementation, not a new scoring model.

The former loader imported two historical experiment scripts to obtain the graph
and reciprocal map. This deployment loader reads those same frozen artifacts
directly. FunctionPredictionService.make_engine retains the score calculation.
"""
import json
import re
from collections import OrderedDict

import numpy as np
from scipy import sparse

from .runtime_config import data_path


class NativeSDInputs:
    def __init__(self):
        mapping = data_path('MAIZE_STRICT_IDENTITY',
                            'experiments/maizenetome_function_prediction_reproduction_v1/cache/strict_identity.json')
        folder = data_path('MAIZE_INM_CACHE',
                           'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/candidate_ranking_20261125_v1/cache')
        self.forward = json.loads(mapping.read_text(encoding='utf-8'))['v4_to_v5']
        self.reverse = {v: k for k, v in self.forward.items()}
        if len(self.forward) != len(self.reverse):
            raise ValueError('Frozen mapping is not reciprocal one-to-one')
        self.nodes = np.array((folder / 'node_order.txt').read_text(encoding='utf-8-sig').splitlines())
        self.index = {g: i for i, g in enumerate(self.nodes)}
        self.graph = sparse.load_npz(folder / 'full_binary_undirected_no_selfloops.npz').tocsr()
        if (self.graph.shape != (30966, 30966) or len(self.index) != 30966
                or self.graph.diagonal().any()):
            raise ValueError('Unexpected frozen SlimIO-lowconf graph')
        self._distances = OrderedDict()

    def native(self, gene):
        return gene if re.fullmatch(r'Zm00001d\d{6}', gene) else self.reverse.get(gene)
