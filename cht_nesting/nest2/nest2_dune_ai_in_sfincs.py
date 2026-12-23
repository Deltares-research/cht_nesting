"""Nest 2 script for nesting DuneAI within hydromt_sfincs SfincsModel.

Reads water level time series from the SfincsModel's sfincs_his.nc output and sets
them as flow boundary conditions on the detail DuneAI model.

The file written is `bc_path/detail.input.bzsfile`. The run script calls this twice:
once for the total water level run, and once for its tide-only twin with
`detail.input.bzsfile` temporarily pointed at the tide file (`dune_ai.bzt`), so
nest2's signature needs no tide-specific argument.
"""

import os
from typing import Any, Optional

import pandas as pd
import xarray as xr


def nest2_dune_ai_in_sfincs(
    overall: Any,
    detail: Any,
    output_path: Optional[str] = None,
    output_file: Optional[str] = None,
    bc_path: Optional[str] = None,
    boundary_water_level_correction: float = 0.0,
    obs_point_prefix: Optional[str] = None,
    **kwargs: Any,
) -> None:
    """Nest a DuneAI model within a SfincsModel.

    Parameters
    ----------
    overall : hydromt_sfincs.SfincsModel
        The coarse SfincsModel whose his output is read.
    detail : cht_dune_ai.DuneAI
        The DuneAI model that receives water level boundary conditions.
    output_path : str, optional
        Directory containing the SfincsModel output files.
    output_file : str, optional
        Name of the his output file. Defaults to "sfincs_his.nc".
    bc_path : str, optional
        If provided, write the boundary conditions to this folder.
    boundary_water_level_correction : float
        Added to every water level (vertical datum correction).
    obs_point_prefix : str, optional
        Prefix of the observation point names nest1 created. Defaults to detail.name.
    """
    if not output_path:
        output_path = str(overall.root.path)
    if not output_file:
        output_file = "sfincs_his.nc"
    prefix = obs_point_prefix or detail.name

    with xr.open_dataset(os.path.join(output_path, output_file)) as ddd:
        index = _station_index(ddd)
        times = ddd.point_zs.coords["time"].values

        for point in detail.flow_boundary_point:
            ist = _find(index, f"{prefix}_{point.name}", output_file)
            point.data = (
                pd.Series(ddd.point_zs.values[:, ist], index=times)
                + boundary_water_level_correction
            )

    if bc_path is not None:
        detail.write_flow_boundary_conditions(
            file_name=os.path.join(bc_path, detail.input.bzsfile)
        )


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
