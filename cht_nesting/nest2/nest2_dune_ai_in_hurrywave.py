"""Nest 2 script for nesting DuneAI within hydromt_hurrywave HurrywaveModel.

Reads wave parameter time series from the HurrywaveModel's hurrywave_his.nc output
and sets them as wave boundary conditions on the detail DuneAI model.

Raises if an observation point is missing from the parent output. The ANN does
not use the optional direction-spread series.
"""

import os
from typing import Any, Optional

import pandas as pd
import xarray as xr


def nest2_dune_ai_in_hurrywave(
    overall: Any,
    detail: Any,
    output_path: Optional[str] = None,
    output_file: Optional[str] = None,
    bc_path: Optional[str] = None,
    obs_point_prefix: Optional[str] = None,
    **kwargs: Any,
) -> None:
    """Nest a DuneAI model within a HurrywaveModel.

    Parameters
    ----------
    overall : hydromt_hurrywave.HurrywaveModel
        The coarse HurrywaveModel whose his output is read.
    detail : cht_dune_ai.DuneAI
        The DuneAI model that receives wave boundary conditions.
    output_path : str, optional
        Directory containing the HurrywaveModel output files.
    output_file : str, optional
        Name of the his output file. Defaults to "hurrywave_his.nc".
    bc_path : str, optional
        If provided, write boundary conditions (.bhs, .btp, .bwd) to this folder.
    obs_point_prefix : str, optional
        Prefix of the observation point names nest1 created. Defaults to detail.name.
    """
    if not output_path:
        output_path = str(overall.root.path)
    if not output_file:
        output_file = "hurrywave_his.nc"
    prefix = obs_point_prefix or detail.name

    with xr.open_dataset(os.path.join(output_path, output_file)) as ddd:
        index = _station_index(ddd)
        times = ddd.point_hm0.coords["time"].values

        for point in detail.wave_boundary_point:
            ist = _find(index, f"{prefix}_{point.name}", output_file)
            df = pd.DataFrame(index=times)
            for variable in ("hm0", "tp", "wavdir", "dirspr"):
                name = f"point_{variable}"
                if name in ddd:
                    df[variable] = ddd[name].values[:, ist]
            point.data = df

    if bc_path is not None:
        detail.write_wave_boundary_conditions(path=bc_path)


def _station_index(ddd: xr.Dataset) -> dict:
    """Lower-case station name -> column index, for byte or string station names."""
    names = []
    for value in ddd.station_name.values:
        if isinstance(value, bytes):
            value = value.decode("utf-8", errors="ignore")
        names.append(str(value).strip().lower())
    return {name: i for i, name in enumerate(names)}


def _find(index: dict, name: str, output_file: str) -> int:
    try:
        return index[name.lower()]
    except KeyError:
        raise ValueError(
            f"observation point {name!r} not found in {output_file}; "
            "was nesting step 1 run for this model?"
        ) from None
