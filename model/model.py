"""Untrusted proposal operator. Separate audited reconstruction in audit.py."""

import numpy as np, scipy.sparse as sp, json, time, resource
from scipy.sparse.linalg import splu

spec = json.load(open("c5g7_benchmark_spec.json"))
td = json.load(open("td.json"))
nu = json.load(open("nu.json"))
dt = lambda x: np.asarray(x, float)


def material(m):
    return spec["materials"][spec["symbol_map"][m]]


