"""Drawing of figures: pages of flat shapes, the 3D painter, and the files.

Needs Pillow; everything drawn in 3D needs PyVista and VTK as well (the
optional install ``polysacc[gui]``).
"""

from polysacc.draw.export import (
    Drawn,
    Previewer,
    Stage,
    compose,
    draw_figure,
    format_of,
    preview,
    write_geometry,
    write_movie,
)

__all__ = [
    "Drawn",
    "Previewer",
    "Stage",
    "compose",
    "draw_figure",
    "format_of",
    "preview",
    "write_geometry",
    "write_movie",
]
