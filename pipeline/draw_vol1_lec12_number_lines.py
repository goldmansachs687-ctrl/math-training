"""Draw the solution number lines for the first-volume inequalities lesson."""

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "docs" / "assets" / "images" / "vol1" / "lec12"
PAPER = "#fffefa"
INK = "#192f29"
AXIS = "#74857a"
ACCENT = "#087358"
WIDTH = 760
ROW_HEIGHT = 150


@dataclass(frozen=True)
class NumberLine:
    part: str
    relation: str
    # A missing endpoint extends without bound in that direction.
    left: str | None = None
    right: str | None = None
    left_closed: bool = False
    right_closed: bool = False


FIGURES = {
    "h01": (
        NumberLine("2.1", "x > −2", left="-2"),
        NumberLine("2.2", "x ≤ 1.5", right="1.5", right_closed=True),
        NumberLine("2.3", "−1 < x < 2", left="-1", right="2"),
        NumberLine("4", "1 < m < 2", left="1", right="2"),
    ),
    "h02": (NumberLine("2", "x ≥ −2", left="-2", left_closed=True),),
    "h03": (NumberLine("2", "x ≤ 2", right="2", right_closed=True),),
    "h05": (NumberLine("2", "3 < x ≤ 4", left="3", right="4", right_closed=True),),
    "h08": (
        NumberLine("1", "x > −2", left="-2"),
        NumberLine("2", "x < 6", right="6"),
        NumberLine("3", "x ≥ 3", left="3", left_closed=True),
        NumberLine("4", "x ≤ 4", right="4", right_closed=True),
    ),
    "h09": (
        NumberLine("1", "−7/3 < x ≤ 1", left="-7/3", right="1", right_closed=True),
        NumberLine("2", "−5/2 ≤ x < 1/2", left="-5/2", right="1/2", left_closed=True),
        NumberLine("3", "−5 < x < 1", left="-5", right="1"),
    ),
    "h10": (
        NumberLine("1", "x > −7", left="-7"),
        NumberLine("2", "x < 26/5", right="26/5"),
    ),
    "h11": (
        NumberLine("1", "x > 42", left="42"),
        NumberLine("2", "x ≥ −5", left="-5", left_closed=True),
        NumberLine("3", "x > 2", left="2"),
    ),
    "h13": (NumberLine("2", "−1 ≤ x < 2", left="-1", right="2", left_closed=True),),
    "v01": (NumberLine("", "x > 2", left="2"),),
}


def font(size):
    candidates = (
        "Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "DejaVuSans.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    )
    for candidate in candidates:
        try:
            return ImageFont.truetype(candidate, size)
        except OSError:
            continue
    raise OSError("需要 Arial 或 DejaVu Sans 绘制数轴标注")


def arrow(draw, x, y, direction, color, length, half_height):
    points = [(x, y), (x - direction * length, y - half_height),
              (x - direction * length, y + half_height)]
    draw.polygon(points, fill=color)


def draw_row(draw, line, top, heading, tick_font):
    endpoints = [(Fraction(label), label, closed) for label, closed in (
        (line.left, line.left_closed), (line.right, line.right_closed),
    ) if label is not None]
    minimum = endpoints[0][0]
    maximum = endpoints[-1][0]
    margin = max(Fraction(1), (maximum - minimum) / 3) if len(endpoints) == 2 else Fraction(2)
    lower, upper = minimum - margin, maximum + margin
    axis_left, axis_right = 64, WIDTH - 64
    axis_y = top + 87

    def coordinate(value):
        return axis_left + round((axis_right - axis_left) * (value - lower) / (upper - lower))

    label = f"({line.part})   {line.relation}" if line.part else line.relation
    draw.text((WIDTH // 2, top + 30), label, font=heading, fill=INK, anchor="mm")
    draw.line((axis_left, axis_y, axis_right - 5, axis_y), fill=AXIS, width=4)
    arrow(draw, axis_right, axis_y, 1, AXIS, 15, 8)

    # Small ticks preserve the numeric scale without competing with solution endpoints.
    labelled_at = [coordinate(point) for point, _, _ in endpoints]
    ticks = range(int(lower) - 1, int(upper) + 2)
    for value in sorted(ticks, key=abs):
        if lower < value < upper and all(abs(coordinate(value) - coordinate(point)) > 21
                                         for point, _, _ in endpoints):
            x = coordinate(value)
            draw.line((x, axis_y - 6, x, axis_y + 6), fill=AXIS, width=2)
            if min(abs(x - existing) for existing in labelled_at) > 76:
                label = str(value).replace("-", "−")
                draw.text((x, axis_y + 24), label, font=tick_font, fill=INK, anchor="mt")
                labelled_at.append(x)

    start = coordinate(minimum) if line.left is not None else axis_left + 6
    end = coordinate(maximum) if line.right is not None else axis_right - 6
    draw.line((start, axis_y, end, axis_y), fill=ACCENT, width=8)
    if line.left is None:
        arrow(draw, axis_left, axis_y, -1, ACCENT, 20, 11)
    if line.right is None:
        arrow(draw, axis_right, axis_y, 1, ACCENT, 20, 11)

    for value, label, closed in endpoints:
        x = coordinate(value)
        draw.ellipse((x - 10, axis_y - 10, x + 10, axis_y + 10),
                     fill=ACCENT if closed else PAPER, outline=ACCENT, width=4)
        draw.text((x, axis_y + 24), label.replace("-", "−"), font=tick_font, fill=INK, anchor="mt")


def main():
    heading = font(33)
    tick_font = font(29)
    for question, lines in FIGURES.items():
        image = Image.new("RGB", (WIDTH, ROW_HEIGHT * len(lines)), PAPER)
        draw = ImageDraw.Draw(image)
        for index, line in enumerate(lines):
            draw_row(draw, line, index * ROW_HEIGHT, heading, tick_font)
        image.save(TARGET / f"answer-{question}.webp", lossless=True, method=6)


if __name__ == "__main__":
    main()
