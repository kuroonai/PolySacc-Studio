"""A page of flat shapes (pictures, lines, polygons, circles, text) and its
writers: SVG, PDF and EPS as vector files, and a picture of pixels.

Lengths are in points (1/72 inch), measured from the lower left corner of the
page, y upwards. The same page gives the same drawing in every format; text
stays text in the vector files.
"""

from __future__ import annotations

import base64
import io
import zlib
from dataclasses import dataclass, field
from typing import Any
from xml.sax.saxutils import escape

import numpy as np
from PIL import Image as PilImage
from PIL import ImageDraw, ImageFont

Rgb = tuple[int, int, int]
Point = tuple[float, float]

# the files that hold a typeface on the usual systems, regular and bold
FONT_FILES: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "arial": (
        ("arial.ttf", "Arial.ttf", "LiberationSans-Regular.ttf", "DejaVuSans.ttf", "Helvetica.ttc"),
        ("arialbd.ttf", "Arial Bold.ttf", "LiberationSans-Bold.ttf", "DejaVuSans-Bold.ttf"),
    ),
    "times": (
        ("times.ttf", "Times New Roman.ttf", "LiberationSerif-Regular.ttf", "DejaVuSerif.ttf"),
        (
            "timesbd.ttf",
            "Times New Roman Bold.ttf",
            "LiberationSerif-Bold.ttf",
            "DejaVuSerif-Bold.ttf",
        ),
    ),
    "courier": (
        ("cour.ttf", "Courier New.ttf", "LiberationMono-Regular.ttf", "DejaVuSansMono.ttf"),
        (
            "courbd.ttf",
            "Courier New Bold.ttf",
            "LiberationMono-Bold.ttf",
            "DejaVuSansMono-Bold.ttf",
        ),
    ),
}
# names of the same typefaces in SVG, and the standard fonts of PDF and PostScript
SVG_FONTS = {
    "arial": "Arial, Helvetica, sans-serif",
    "times": "'Times New Roman', Times, serif",
    "courier": "'Courier New', Courier, monospace",
}
BASE_FONTS = {
    "arial": ("Helvetica", "Helvetica-Bold"),
    "times": ("Times-Roman", "Times-Bold"),
    "courier": ("Courier", "Courier-Bold"),
}
_fonts: dict[tuple[str, bool, int], Any] = {}
# Greek letters are written with the standard font Symbol in PDF and EPS,
# whose other fonts have no Greek; each letter and its code in that font
_GREEK = dict(
    zip(
        "\u03b1\u03b2\u03b3\u03b4\u03b5\u03b6\u03b7\u03b8\u03b9\u03ba\u03bb\u03bc"
        "\u03bd\u03be\u03bf\u03c0\u03c1\u03c3\u03c4\u03c5\u03c6\u03c7\u03c8\u03c9"
        "\u0391\u0392\u0393\u0394\u0395\u0396\u0397\u0398\u0399\u039a\u039b\u039c"
        "\u039d\u039e\u039f\u03a0\u03a1\u03a3\u03a4\u03a5\u03a6\u03a7\u03a8\u03a9",
        "abgdezhqiklmnxoprstufcyw" + "ABGDEZHQIKLMNXOPRSTUFCYW",
    )
)
# and the arrows and signs of comparison of that font
_GREEK.update({"\u2192": "\xae", "\u2190": "\xac", "\u2194": "\xab", "\u2264": "\xa3",
               "\u2265": "\xb3", "\u2248": "\xbb"})  # fmt: skip
# signs that Latin-1 (EPS) lacks, and what is written for them
_PLAIN = {"\u2014": "-", "\u2013": "-", "\u2212": "-", "\u2019": "'", "\u2018": "'",
          "\u201c": '"', "\u201d": '"', "\u2026": "...", "\u20ac": "EUR"}  # fmt: skip


def _runs(text: str, encoding: str) -> list[tuple[bool, str]]:
    """A text as pieces for PDF or PostScript: (in the font Symbol?, the piece
    as a string literal without its brackets). A sign the encoding lacks is
    written by its plain form, or as a question mark."""
    pieces: list[tuple[bool, bytearray]] = []
    for sign in text:
        greek = sign in _GREEK
        if greek:
            raw = _GREEK[sign].encode("latin-1")
        else:
            try:
                raw = sign.encode(encoding)
            except UnicodeEncodeError:
                raw = _PLAIN.get(sign, "?").encode(encoding, errors="replace")
        if pieces and pieces[-1][0] == greek:
            pieces[-1][1].extend(raw)
        else:
            pieces.append((greek, bytearray(raw)))
    return [
        (
            greek,
            "".join(
                f"\\{chr(byte)}"
                if chr(byte) in "()\\"
                else chr(byte)
                if 32 <= byte < 127
                else f"\\{byte:03o}"
                for byte in raw
            ),
        )
        for greek, raw in pieces
    ]


def font(name: str, bold: bool, pixels: float) -> Any:
    """The typeface at a size in pixels, for drawing and measuring."""
    size = max(round(pixels), 1)
    key = (name, bold, size)
    if key not in _fonts:
        found: Any = None
        for file in FONT_FILES.get(name, FONT_FILES["arial"])[1 if bold else 0]:
            try:
                found = ImageFont.truetype(file, size)
                break
            except OSError:
                continue
        _fonts[key] = found if found is not None else ImageFont.load_default(size)
    return _fonts[key]


def text_width(text: str, size: float, name: str = "arial", bold: bool = False) -> float:
    """The width of a line of text at ``size`` points, in points."""
    scale = 8.0  # measured large, so that rounding to pixels does not show
    return float(font(name, bold, size * scale).getlength(text)) / scale


@dataclass
class Picture:
    """An image of pixels, (rows, columns, 3 or 4) of 0 to 255, placed with its
    lower left corner at ``x``, ``y``."""

    pixels: Any
    x: float
    y: float
    width: float
    height: float


@dataclass
class Line:
    points: list[Point]
    width: float = 1.0
    colour: Rgb = (0, 0, 0)
    opacity: float = 1.0
    closed: bool = False


@dataclass
class Polygon:
    points: list[Point]
    fill: Rgb | None = (0, 0, 0)
    stroke: Rgb | None = None
    stroke_width: float = 0.5
    opacity: float = 1.0


@dataclass
class Circle:
    x: float
    y: float
    radius: float
    fill: Rgb | None = (0, 0, 0)
    stroke: Rgb | None = None
    stroke_width: float = 0.5
    opacity: float = 1.0


@dataclass
class Label:
    """A line of text. ``anchor``: which point of the text is at ``x``, ``y``
    (start, middle or end of the baseline). ``halo``: a border of that colour
    behind the letters, so that they stay readable on the drawing."""

    x: float
    y: float
    text: str
    size: float = 8.0
    colour: Rgb = (0, 0, 0)
    anchor: str = "start"
    bold: bool = False
    halo: Rgb | None = None
    font: str = "arial"


Shape = Picture | Line | Polygon | Circle | Label


@dataclass
class Page:
    """Shapes in the order in which they are painted."""

    width: float
    height: float
    background: Rgb | None = (255, 255, 255)  # None: transparent
    shapes: list[Shape] = field(default_factory=list)

    def add(self, *shapes: Shape) -> None:
        self.shapes.extend(shapes)

    # ---------------------------------------------------------------- pixels
    def to_image(self, dpi: float, over: Any = None, size: tuple[int, int] | None = None) -> Any:
        """The page as a picture (RGBA) at ``dpi`` dots per inch. ``over``: a
        picture of that size to paint on, instead of the background. ``size``:
        the exact number of pixels, where rounding the height could give one
        more or less."""
        s = dpi / 72.0
        size = size or (max(round(self.width * s), 1), max(round(self.height * s), 1))
        if over is not None:
            image = over.convert("RGBA")
            if image.size != size:
                image = image.resize(size, PilImage.Resampling.LANCZOS)
        else:
            image = PilImage.new(
                "RGBA",
                size,
                (*(self.background or (255, 255, 255)), 0 if self.background is None else 255),
            )
        height = size[1]

        def at(point: Point) -> tuple[float, float]:
            return point[0] * s, height - point[1] * s

        # shapes are painted four times as large and reduced, which smooths their edges
        factor = 1 if max(size) > 6000 else 2
        layer: Any = None
        pen: Any = None

        def start() -> None:
            nonlocal layer, pen
            layer = PilImage.new("RGBA", (size[0] * factor, size[1] * factor), (0, 0, 0, 0))
            pen = ImageDraw.Draw(layer)

        def flush() -> None:
            nonlocal image, layer
            if layer is not None:
                small = layer.resize(size, PilImage.Resampling.LANCZOS) if factor > 1 else layer
                image = PilImage.alpha_composite(image, small)
                layer = None

        def big(point: Point) -> tuple[float, float]:
            x, y = at(point)
            return x * factor, y * factor

        for shape in self.shapes:
            if isinstance(shape, Picture):
                flush()
                picture = PilImage.fromarray(np.asarray(shape.pixels, dtype=np.uint8)).convert(
                    "RGBA"
                )
                box = (round(shape.width * s), round(shape.height * s))
                if picture.size != box:
                    picture = picture.resize(box, PilImage.Resampling.LANCZOS)
                x, y = at((shape.x, shape.y + shape.height))
                image.alpha_composite(picture, (round(x), round(y)))
                continue
            if layer is None:
                start()
            if isinstance(shape, Label):
                face = font(shape.font, shape.bold, shape.size * s * factor)
                x, y = big((shape.x, shape.y))
                anchor = {"start": "ls", "middle": "ms", "end": "rs"}[shape.anchor]
                if shape.halo is not None:
                    pen.text(
                        (x, y),
                        shape.text,
                        font=face,
                        fill=(*shape.halo, 255),
                        anchor=anchor,
                        stroke_width=max(round(shape.size * s * factor * 0.12), 1),
                        stroke_fill=(*shape.halo, 255),
                    )
                pen.text((x, y), shape.text, font=face, fill=(*shape.colour, 255), anchor=anchor)
                continue
            alpha = round(255 * shape.opacity)
            if alpha >= 255:
                self._paint(pen, shape, big, s * factor, 255, (0.0, 0.0))
                continue
            # a see-through shape is painted on a piece of its own and laid
            # over what is there: painting it straight on would wipe that out
            if isinstance(shape, Circle):
                spots = [big((shape.x, shape.y))]
                reach = (shape.radius + shape.stroke_width) * s * factor + 2.0
            else:
                spots = [big(point) for point in shape.points]
                thick = shape.width if isinstance(shape, Line) else shape.stroke_width
                reach = thick * s * factor + 2.0
            left = max(int(min(x for x, _ in spots) - reach), 0)
            top = max(int(min(y for _, y in spots) - reach), 0)
            right = min(int(max(x for x, _ in spots) + reach) + 1, layer.size[0])
            bottom = min(int(max(y for _, y in spots) + reach) + 1, layer.size[1])
            if right <= left or bottom <= top:
                continue
            piece = PilImage.new("RGBA", (right - left, bottom - top), (0, 0, 0, 0))
            self._paint(ImageDraw.Draw(piece), shape, big, s * factor, alpha, (left, top))
            layer.alpha_composite(piece, (left, top))
        flush()
        return image

    @staticmethod
    def _paint(
        pen: Any, shape: Any, big: Any, scale: float, alpha: int, origin: tuple[float, float]
    ) -> None:
        """Paint a line, polygon or circle; ``origin`` is taken off its place."""

        def at(point: Point) -> tuple[float, float]:
            x, y = big(point)
            return x - origin[0], y - origin[1]

        if isinstance(shape, Line):
            points = [at(point) for point in shape.points]
            if shape.closed:
                points.append(points[0])
            width = max(round(shape.width * scale), 1)
            pen.line(points, fill=(*shape.colour, alpha), width=width, joint="curve")
            if width > 2:  # round ends
                r = width / 2.0
                for x, y in (points[0], points[-1]):
                    pen.ellipse((x - r, y - r, x + r, y + r), fill=(*shape.colour, alpha))
            return
        fill = None if shape.fill is None else (*shape.fill, alpha)
        outline = None if shape.stroke is None else (*shape.stroke, alpha)
        width = max(round(shape.stroke_width * scale), 1)
        if isinstance(shape, Polygon):
            pen.polygon(
                [at(point) for point in shape.points], fill=fill, outline=outline, width=width
            )
        else:
            x, y = at((shape.x, shape.y))
            r = shape.radius * scale
            pen.ellipse((x - r, y - r, x + r, y + r), fill=fill, outline=outline, width=width)

    # ------------------------------------------------------------------- SVG
    def to_svg(self) -> str:
        h = self.height

        def colour(rgb: Rgb) -> str:
            return "#{:02X}{:02X}{:02X}".format(*rgb)

        def look(fill: Rgb | None, stroke: Rgb | None, width: float, opacity: float) -> str:
            text = f'fill="{colour(fill) if fill else "none"}"'
            if stroke is not None:
                text += f' stroke="{colour(stroke)}" stroke-width="{width:.3f}"'
                text += ' stroke-linecap="round" stroke-linejoin="round"'
            if opacity < 1.0:
                text += f' opacity="{opacity:.3f}"'
            return text

        def path(points: list[Point]) -> str:
            return " ".join(f"{x:.2f},{h - y:.2f}" for x, y in points)

        out = [
            '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
            '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
            f'width="{self.width:.2f}pt" height="{h:.2f}pt" '
            f'viewBox="0 0 {self.width:.2f} {h:.2f}">',
            "<desc>Written by PolySacc Studio</desc>",
        ]
        if self.background is not None:
            out.append(f'<rect width="100%" height="100%" fill="{colour(self.background)}"/>')
        for shape in self.shapes:
            if isinstance(shape, Picture):
                buffer = io.BytesIO()
                PilImage.fromarray(np.asarray(shape.pixels, dtype=np.uint8)).save(buffer, "PNG")
                data = base64.b64encode(buffer.getvalue()).decode("ascii")
                out.append(
                    f'<image x="{shape.x:.2f}" y="{h - shape.y - shape.height:.2f}" '
                    f'width="{shape.width:.2f}" height="{shape.height:.2f}" '
                    f'preserveAspectRatio="none" xlink:href="data:image/png;base64,{data}"/>'
                )
            elif isinstance(shape, Line):
                tag = "polygon" if shape.closed else "polyline"
                out.append(
                    f'<{tag} points="{path(shape.points)}" '
                    f"{look(None, shape.colour, shape.width, shape.opacity)}/>"
                )
            elif isinstance(shape, Polygon):
                out.append(
                    f'<polygon points="{path(shape.points)}" '
                    f"{look(shape.fill, shape.stroke, shape.stroke_width, shape.opacity)}/>"
                )
            elif isinstance(shape, Circle):
                out.append(
                    f'<circle cx="{shape.x:.2f}" cy="{h - shape.y:.2f}" r="{shape.radius:.2f}" '
                    f"{look(shape.fill, shape.stroke, shape.stroke_width, shape.opacity)}/>"
                )
            else:
                weight = ' font-weight="bold"' if shape.bold else ""
                common = (
                    f'x="{shape.x:.2f}" y="{h - shape.y:.2f}" font-size="{shape.size:.2f}" '
                    f'font-family="{SVG_FONTS.get(shape.font, SVG_FONTS["arial"])}"{weight} '
                    f'text-anchor="{shape.anchor}"'
                )
                if shape.halo is not None:
                    out.append(
                        f'<text {common} fill="{colour(shape.halo)}" stroke="{colour(shape.halo)}" '
                        f'stroke-width="{shape.size * 0.24:.2f}" stroke-linejoin="round">'
                        f"{escape(shape.text)}</text>"
                    )
                out.append(
                    f'<text {common} fill="{colour(shape.colour)}">{escape(shape.text)}</text>'
                )
        out.append("</svg>")
        return "\n".join(out) + "\n"

    # ------------------------------------------------------------------- PDF
    def to_pdf(self) -> bytes:
        objects: list[bytes] = []

        def add(body: bytes) -> int:
            objects.append(body)
            return len(objects)

        def stream(data: bytes, extra: str = "") -> bytes:
            packed = zlib.compress(data, 9)
            head = f"<< /Length {len(packed)} /Filter /FlateDecode {extra}>>\nstream\n"
            return head.encode("latin-1") + packed + b"\nendstream"

        def rgb(colour: Rgb) -> str:
            return " ".join(f"{value / 255:.3f}" for value in colour)

        fonts: dict[str, str] = {}
        states: dict[float, str] = {}
        images: dict[str, int] = {}
        ops: list[str] = []

        def state(opacity: float) -> None:
            if opacity < 1.0:
                name = states.setdefault(round(opacity, 3), f"G{len(states) + 1}")
                ops.append(f"/{name} gs")

        def outline(points: list[Point], close: bool) -> str:
            first, *rest = points
            text = f"{first[0]:.2f} {first[1]:.2f} m " + " ".join(
                f"{x:.2f} {y:.2f} l" for x, y in rest
            )
            return text + (" h" if close else "")

        def paint(fill: Rgb | None, stroke: Rgb | None, width: float) -> str:
            text = ""
            if fill is not None:
                text += f"{rgb(fill)} rg "
            if stroke is not None:
                text += f"{rgb(stroke)} RG {width:.3f} w 1 J 1 j "
            return text

        def finish(fill: Rgb | None, stroke: Rgb | None) -> str:
            return "B" if fill is not None and stroke is not None else "f" if fill else "S"

        if self.background is not None:
            ops.append(f"{rgb(self.background)} rg 0 0 {self.width:.2f} {self.height:.2f} re f")
        for shape in self.shapes:
            ops.append("q")
            if isinstance(shape, Picture):
                pixels = np.asarray(shape.pixels, dtype=np.uint8)
                rows, columns = pixels.shape[:2]
                mask = ""
                if pixels.shape[2] == 4:
                    alpha = add(
                        stream(
                            pixels[:, :, 3].tobytes(),
                            f"/Type /XObject /Subtype /Image /Width {columns} /Height "
                            f"{rows} /ColorSpace /DeviceGray /BitsPerComponent 8 ",
                        )
                    )
                    mask = f"/SMask {alpha} 0 R "
                number = add(
                    stream(
                        np.ascontiguousarray(pixels[:, :, :3]).tobytes(),
                        f"/Type /XObject /Subtype /Image /Width {columns} /Height {rows} "
                        f"/ColorSpace /DeviceRGB /BitsPerComponent 8 {mask}",
                    )
                )
                name = f"I{len(images) + 1}"
                images[name] = number
                ops.append(
                    f"{shape.width:.2f} 0 0 {shape.height:.2f} {shape.x:.2f} {shape.y:.2f} cm "
                    f"/{name} Do"
                )
            elif isinstance(shape, Line):
                state(shape.opacity)
                ops.append(
                    paint(None, shape.colour, shape.width)
                    + outline(shape.points, shape.closed)
                    + " S"
                )
            elif isinstance(shape, Polygon):
                state(shape.opacity)
                ops.append(
                    paint(shape.fill, shape.stroke, shape.stroke_width)
                    + outline(shape.points, True)
                    + " "
                    + finish(shape.fill, shape.stroke)
                )
            elif isinstance(shape, Circle):
                state(shape.opacity)
                x, y, r = shape.x, shape.y, shape.radius
                k = 0.5522847498 * r  # four Bezier curves make a circle
                ops.append(
                    paint(shape.fill, shape.stroke, shape.stroke_width) + f"{x + r:.2f} {y:.2f} m "
                    f"{x + r:.2f} {y + k:.2f} {x + k:.2f} {y + r:.2f} {x:.2f} {y + r:.2f} c "
                    f"{x - k:.2f} {y + r:.2f} {x - r:.2f} {y + k:.2f} {x - r:.2f} {y:.2f} c "
                    f"{x - r:.2f} {y - k:.2f} {x - k:.2f} {y - r:.2f} {x:.2f} {y - r:.2f} c "
                    f"{x + k:.2f} {y - r:.2f} {x + r:.2f} {y - k:.2f} {x + r:.2f} {y:.2f} c h "
                    + finish(shape.fill, shape.stroke)
                )
            else:
                base = BASE_FONTS.get(shape.font, BASE_FONTS["arial"])[1 if shape.bold else 0]
                name = fonts.setdefault(base, f"F{len(fonts) + 1}")
                width = text_width(shape.text, shape.size, shape.font, shape.bold)
                x = shape.x - {"start": 0.0, "middle": width / 2.0, "end": width}[shape.anchor]
                shown = " ".join(
                    f"/{fonts.setdefault('Symbol', f'F{len(fonts) + 1}') if greek else name} "
                    f"{shape.size:.2f} Tf ({literal}) Tj"
                    for greek, literal in _runs(shape.text, "cp1252")
                )
                where = f"BT {x:.2f} {shape.y:.2f} Td {shown} ET"
                if shape.halo is not None:
                    ops.append(f"{rgb(shape.halo)} RG {shape.size * 0.24:.2f} w 1 j 1 Tr {where}")
                ops.append(f"{rgb(shape.colour)} rg 0 Tr {where}")
            ops.append("Q")

        content = add(stream("\n".join(ops).encode("latin-1")))
        font_entries = ""
        for base, name in fonts.items():
            number = add(
                f"<< /Type /Font /Subtype /Type1 /BaseFont /{base}"
                f"{'' if base == 'Symbol' else ' /Encoding /WinAnsiEncoding'} >>".encode("latin-1")
            )
            font_entries += f"/{name} {number} 0 R "
        state_entries = "".join(
            f"/{name} << /Type /ExtGState /ca {opacity} /CA {opacity} >> "
            for opacity, name in states.items()
        )
        image_entries = "".join(f"/{name} {number} 0 R " for name, number in images.items())
        resources = (
            f"<< /Font << {font_entries}>> /ExtGState << {state_entries}>> "
            f"/XObject << {image_entries}>> >>"
        )
        pages = len(objects) + 2
        page = add(
            f"<< /Type /Page /Parent {pages} 0 R "
            f"/MediaBox [0 0 {self.width:.2f} {self.height:.2f}] "
            f"/Contents {content} 0 R /Resources {resources} >>".encode("latin-1")
        )
        add(f"<< /Type /Pages /Kids [{page} 0 R] /Count 1 >>".encode("latin-1"))
        catalog = add(f"<< /Type /Catalog /Pages {pages} 0 R >>".encode("latin-1"))
        info = add(b"<< /Producer (PolySacc Studio) >>")

        out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        offsets = []
        for number, body in enumerate(objects, start=1):
            offsets.append(len(out))
            out += f"{number} 0 obj\n".encode("latin-1") + body + b"\nendobj\n"
        start = len(out)
        out += f"xref\n0 {len(objects) + 1}\n0000000000 65535 f \n".encode("latin-1")
        out += b"".join(f"{offset:010d} 00000 n \n".encode("latin-1") for offset in offsets)
        out += (
            f"trailer\n<< /Size {len(objects) + 1} /Root {catalog} 0 R /Info {info} 0 R >>\n"
            f"startxref\n{start}\n%%EOF\n"
        ).encode("latin-1")
        return bytes(out)

    # ------------------------------------------------------------------- EPS
    def to_eps(self) -> str:
        """Encapsulated PostScript. The format knows no transparency: a shape
        that is partly transparent is painted with its colour mixed with white."""

        def rgb(colour: Rgb, opacity: float = 1.0) -> str:
            mixed = [255 - (255 - value) * opacity for value in colour]
            return " ".join(f"{value / 255:.3f}" for value in mixed) + " setrgbcolor"

        def outline(points: list[Point], close: bool) -> str:
            first, *rest = points
            text = f"newpath {first[0]:.2f} {first[1]:.2f} moveto " + " ".join(
                f"{x:.2f} {y:.2f} lineto" for x, y in rest
            )
            return text + (" closepath" if close else "")

        out = [
            "%!PS-Adobe-3.0 EPSF-3.0",
            f"%%BoundingBox: 0 0 {int(np.ceil(self.width))} {int(np.ceil(self.height))}",
            f"%%HiResBoundingBox: 0 0 {self.width:.2f} {self.height:.2f}",
            "%%Creator: PolySacc Studio",
            "%%LanguageLevel: 2",
            "%%EndComments",
            "1 setlinecap 1 setlinejoin",
            # the standard fonts with the Latin-1 encoding, for letters such as the angstrom sign
            "/latin { findfont dup length dict begin { 1 index /FID ne { def } { pop pop } "
            "ifelse } forall /Encoding ISOLatin1Encoding 256 array copy dup 39 /quotesingle put "
            "dup 96 /grave put def currentdict end definefont pop } def",
        ]
        used: set[str] = set()
        if self.background is not None:
            out.append(f"{rgb(self.background)} 0 0 {self.width:.2f} {self.height:.2f} rectfill")
        for shape in self.shapes:
            out.append("gsave")
            if isinstance(shape, Picture):
                pixels = np.asarray(shape.pixels, dtype=np.float64)
                if pixels.shape[2] == 4:  # on white
                    alpha = pixels[:, :, 3:4] / 255.0
                    pixels = pixels[:, :, :3] * alpha + 255.0 * (1.0 - alpha)
                data = np.round(pixels[:, :, :3]).astype(np.uint8)
                rows, columns = data.shape[:2]
                out.append(
                    f"{shape.x:.2f} {shape.y:.2f} translate "
                    f"{shape.width:.2f} {shape.height:.2f} scale"
                )
                out.append(f"/line {columns * 3} string def")
                out.append(
                    f"{columns} {rows} 8 [{columns} 0 0 -{rows} 0 {rows}] "
                    "{ currentfile line readhexstring pop } false 3 colorimage"
                )
                out.extend(row.tobytes().hex() for row in data)
            elif isinstance(shape, Line):
                out.append(
                    f"{rgb(shape.colour, shape.opacity)} {shape.width:.3f} setlinewidth "
                    f"{outline(shape.points, shape.closed)} stroke"
                )
            elif isinstance(shape, Polygon | Circle):
                if isinstance(shape, Polygon):
                    form = outline(shape.points, True)
                else:
                    form = (
                        f"newpath {shape.x:.2f} {shape.y:.2f} {shape.radius:.2f} 0 360 arc "
                        "closepath"
                    )
                if shape.fill is not None:
                    out.append(f"{rgb(shape.fill, shape.opacity)} {form} fill")
                if shape.stroke is not None:
                    out.append(
                        f"{rgb(shape.stroke, shape.opacity)} {shape.stroke_width:.3f} "
                        f"setlinewidth {form} stroke"
                    )
            else:
                base = BASE_FONTS.get(shape.font, BASE_FONTS["arial"])[1 if shape.bold else 0]
                if base not in used:
                    used.add(base)
                    out.append(f"/{base}-L /{base} latin")
                pieces = _runs(shape.text, "latin-1")
                width = text_width(shape.text, shape.size, shape.font, shape.bold)
                x = shape.x - {"start": 0.0, "middle": width / 2.0, "end": width}[shape.anchor]
                if len(pieces) == 1 and not pieces[0][0]:  # one font: PostScript measures it
                    x = shape.x
                    shift = {
                        "start": "",
                        "middle": f"({pieces[0][1]}) stringwidth pop 2 div neg 0 rmoveto ",
                        "end": f"({pieces[0][1]}) stringwidth pop neg 0 rmoveto ",
                    }[shape.anchor]
                else:
                    shift = ""

                fonts_of = [
                    f"/{'Symbol' if greek else base + '-L'} findfont {shape.size:.2f} "
                    f"scalefont setfont ({literal})"
                    for greek, literal in pieces
                ]
                start = f"{x:.2f} {shape.y:.2f} moveto {shift}"
                outlined = " ".join(f"{piece} false charpath" for piece in fonts_of)
                filled = " ".join(f"{piece} show" for piece in fonts_of)
                out.append(f"/{base}-L findfont {shape.size:.2f} scalefont setfont")
                if shape.halo is not None:
                    out.append(
                        f"{rgb(shape.halo)} {shape.size * 0.24:.2f} setlinewidth "
                        f"newpath {start}{outlined} stroke"
                    )
                out.append(f"{rgb(shape.colour)} newpath {start}{filled}")
            out.append("grestore")
        out += ["showpage", "%%EOF"]
        return "\n".join(out) + "\n"
