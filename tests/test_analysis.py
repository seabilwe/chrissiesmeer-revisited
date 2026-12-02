import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import analysis as A  # noqa: E402


def frame(label, cores):
    return pd.DataFrame({"label": label, "year": A.YEARS[:len(cores)], "core": cores, "wetness": cores})


def test_permanent_pan():
    yr = frame(1, [100] * 35)
    assert A.classify(yr).loc[1, "regime"] == "Permanent"


def test_seasonal_pan():
    yr = frame(2, [60] * 35)
    assert A.classify(yr).loc[2, "regime"] == "Seasonal"


def test_temporary_pan():
    cores = [80 if i % 3 == 0 else 0 for i in range(35)]
    yr = frame(3, cores)
    assert A.classify(yr).loc[3, "regime"] == "Temporary"


def test_unsure_years_are_ignored():
    cores = [100] * 35
    for i, y in enumerate(A.YEARS):
        if y in A.UNSURE:
            cores[i] = 0
    r = A.classify(frame(4, cores)).loc[4]
    assert r.regime == "Permanent" and r.share_years_full == 1.0


def test_field_units_are_microsiemens():
    # The 2018 sheet says mS/cm; values of 100-4000 only make sense as uS/cm (sea water is about 50 000 uS/cm)
    f = A.field.__doc__
    assert "microsiemens" in f


def test_thresholds_are_sane():
    assert 0 < A.PAN_SEEN < A.WET_YEAR <= 100
    assert A.MIN_PIXELS * A.PIX_KM2 >= 0.0098
