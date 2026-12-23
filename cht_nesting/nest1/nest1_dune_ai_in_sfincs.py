"""Nest 1 script for nesting DuneAI within hydromt_sfincs SfincsModel.

Adds observation points to the overall SfincsModel at the flow boundary point
locations of the detail DuneAI model. CoSMoS calls this for the total-water-level
run and for its tide-only twin, so both write output at the same points.
"""

from typing import Any

from pyproj import Transformer


def nest1_dune_ai_in_sfincs(overall: Any, detail: Any) -> None:
    """Add observation points to the overall SfincsModel at DuneAI flow boundary locations.

    Parameters
    ----------
    overall : hydromt_sfincs.SfincsModel
        The coarse SfincsModel that receives the new observation points.
    detail : cht_dune_ai.DuneAI
        The DuneAI model whose flow boundary points are used.
    """
    if overall.config.get("qtrfile") is not None:
        overall_crs = overall.quadtree_grid.crs
    else:
        overall_crs = overall.grid.crs

    transformer = Transformer.from_crs(detail.crs, overall_crs, always_xy=True)

    for point in detail.flow_boundary_point:
        name = f"{detail.name}_{point.name}"
        x, y = transformer.transform(point.geometry.x, point.geometry.y)
        overall.observation_points.add_point(x, y, name)
