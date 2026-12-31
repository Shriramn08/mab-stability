"""Loading digitized stability data from CSV."""

import numpy as np


def load_series(path, clamp_negative_t=True):
    """Read a two-column CSV of (time, %aggregate) and return sorted arrays.

    WebPlotDigitizer exports rows in the order you clicked, not in time order,
    so the rows are sorted here. Sorting the time column alone would scramble it
    against the percentage column; argsort plus row indexing keeps pairs
    together.

    Digitizing jitter can put a point slightly before zero. clamp_negative_t
    raises those to zero. It is an argument rather than a hidden decision, and
    which way it was set belongs in data/README.md.
    """
    arr = np.loadtxt(path, delimiter=",")
    arr = arr[np.argsort(arr[:, 0])]
    t, pct = arr[:, 0], arr[:, 1]
    if clamp_negative_t:
        t = np.clip(t, 0.0, None)
    return t, pct