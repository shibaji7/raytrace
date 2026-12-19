"""run_fixed.py, but reading only the GITM time steps 06:30-09:00 every 5 min.

The file holds 306 one-minute steps and a run that loads them all peaks near 8 GB.
The values that are read are unchanged.
"""

import runpy
from pathlib import Path

import numpy as np
import xarray as xr

_open = xr.open_dataset


def _open_window(path, *args, **kwargs):
    ds = _open(path, *args, **kwargs)
    if str(path).endswith("result_202112_euv-002.nc") or "/GITM/" in str(path):
        minute = ds.hour.values * 60 + ds.minute.values
        keep = np.where((minute >= 390) & (minute <= 540) & (minute % 5 == 0))[0]
        assert len(keep) == 31, len(keep)
        ds = ds.isel(time=keep)
    return ds


xr.open_dataset = _open_window
runpy.run_path(str(Path(__file__).with_name("run_fixed.py")), run_name="__main__")
