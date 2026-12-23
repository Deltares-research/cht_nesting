"""Nest 1 script for nesting DuneAI within hydromt_hurrywave HurrywaveModel.

Adds observation points to the overall HurrywaveModel at the wave boundary
point locations of the detail DuneAI model.
"""

from typing import Any

from pyproj import Transformer


def nest1_dune_ai_in_hurrywave(overall: Any, detail: Any) -> None:
    """Add observation points to the overall HurrywaveModel at DuneAI wave boundary locations.

    Parameters
    ----------
    overall : hydromt_hurrywave.HurrywaveModel
        The coarse HurrywaveModel that receives the new observation points.
    detail : cht_dune_ai.DuneAI
        The DuneAI model whose wave boundary points are used.
    """
    transformer = Transformer.from_crs(detail.crs, overall.crs, always_xy=True)

    for point in detail.wave_boundary_point:
        name = f"{detail.name}_{point.name}"
        x, y = transformer.transform(point.geometry.x, point.geometry.y)
        overall.observation_points.add_point(x, y, name)
