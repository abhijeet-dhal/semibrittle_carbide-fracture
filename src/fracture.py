"""Screen for abrupt load changes during increasing displacement."""
from math import isfinite


def detect_drops(depth, force, threshold):
    """Yield (post-step sample index, force loss) in input force units."""
    if len(depth) != len(force) or not isfinite(threshold) or threshold <= 0:
        raise ValueError("Use equal-length traces and a positive threshold")
    if any(not isfinite(x) for series in (depth, force) for x in series):
        raise ValueError("Nonfinite sample")
    for i in range(1, len(force)):
        loss = force[i-1] - force[i]
        if depth[i] > depth[i-1] and loss >= threshold:
            yield i, loss
