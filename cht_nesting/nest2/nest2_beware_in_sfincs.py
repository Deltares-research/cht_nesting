"""
Nest 2 script for nesting a BEWARE model within a hydromt_sfincs SfincsModel.

Reads water level time series from the overall SfincsModel's ``sfincs_his.nc``
at the BEWARE flow boundary points (the observation points that nest 1 added,
named ``<prefix>_<point name>``) and sets them as flow boundary conditions on
the detail BEWARE model.

Only the ``"flow"`` option is implemented.
"""

import os
from typing import Any, List, Optional

import numpy as np
import pandas as pd
import xarray as xr


def nest2_beware_in_sfincs(
    overall: Any,
    detail: Any,
    obs_point_prefix: Optional[str] = None,
    output_path: Optional[str] = None,
    output_file: Optional[str] = None,
    boundary_water_level_correction: float = 0.0,
    option: Optional[str] = "flow",
    bc_path: Optional[str] = None,
    **kwargs: Any,
) -> None:
    """Nest a BEWARE model within a hydromt_sfincs SfincsModel (flow BCs only).

    Parameters
    ----------
    overall : hydromt_sfincs.SfincsModel
        The coarse SfincsModel whose ``sfincs_his.nc`` is read.
    detail : BEWARE
        The BEWARE model that receives the water level boundary conditions in
        ``detail.flow_boundary_point``.
    obs_point_prefix : str, optional
        Prefix of the observation point names in the overall model. Defaults
        to ``detail.name`` (as used by nest 1).
    output_path : str, optional
        Directory containing the overall model output. Defaults to the root of
        the overall model.
    output_file : str, optional
        Name of the SFINCS his file. Defaults to ``"sfincs_his.nc"``.
    boundary_water_level_correction : float, optional
        Uniform offset (metres) added to every boundary time series.
    option : str, optional
        Nesting option; only ``"flow"`` is supported.
    bc_path : str, optional
        If provided, write the boundary conditions (``detail.input.bzsfile``)
        to this folder.
    **kwargs : Any
        Extra keyword arguments are ignored, so that the function can be
        called through the :func:`nest2` dispatcher.

    Raises
    ------
    NotImplementedError
        If *option* is anything other than ``"flow"``.
    ValueError
        If a boundary point is not found in the his file.
    """
    if option != "flow":
        raise NotImplementedError(
            "Only option='flow' is implemented for nest2_beware_in_sfincs."
        )

    if not output_path:
        output_path = str(overall.root.path)
    if not output_file:
        output_file = "sfincs_his.nc"
    if not obs_point_prefix:
        obs_point_prefix = detail.name

    point_names: List[str] = [
        f"{obs_point_prefix}_{point.name}" for point in detail.flow_boundary_point
    ]

    fn_his = os.path.join(output_path, output_file)
    ds = xr.open_dataset(fn_his)
    all_stations: List[str] = [
        s.decode("utf-8").strip()
        if isinstance(s, (bytes, np.bytes_))
        else str(s).strip()
        for s in ds["station_name"].values
    ]
    station_index = {st.lower(): ist for ist, st in enumerate(all_stations)}

    ireq: List[int] = []
    for pname in point_names:
        if pname.lower() not in station_index:
            ds.close()
            raise ValueError(
                f"Observation point '{pname}' not found in '{fn_his}'. "
                f"Available stations: {all_stations}"
            )
        ireq.append(station_index[pname.lower()])

    times = pd.DatetimeIndex(ds["time"].values)
    zs = ds["point_zs"].values[:, ireq]
    ds.close()

    # Points that were dry or outside the active grid give -999
    zs = np.where(zs == -999.0, 0.0, zs)

    for icol, point in enumerate(detail.flow_boundary_point):
        point.data = (
            pd.Series(zs[:, icol], index=times) + boundary_water_level_correction
        )

    if bc_path is not None:
        detail.write_flow_boundary_conditions(
            file_name=os.path.join(bc_path, detail.input.bzsfile)
        )
