"""绘制第 7 讲习题 2 的差的平方解答图。"""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "docs/assets/images/vol1/lec07/answer-h11.webp"
INK = "#192f29"
PAPER = "#fffefa"


def font(size):
    for name in ("DejaVuSans.ttf", "/System/Library/Fonts/Supplemental/Arial.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def main():
    image = Image.new("RGB", (680, 500), PAPER)
    draw = ImageDraw.Draw(image)
    measure_font = font(27)
    area_font = font(25)
    left, top, right, bottom = 165, 73, 525, 433
    cut_x, cut_y = 404, 194

    regions = (
        ((left, top, cut_x, cut_y), "#f6e6c2", "b(a − b)"),
        ((cut_x, top, right, cut_y), "#f2c980", "b²"),
        ((left, cut_y, cut_x, bottom), "#d6eadb", "(a − b)²"),
        ((cut_x, cut_y, right, bottom), "#f6e6c2", "b(a − b)"),
    )
    for bounds, fill, label in regions:
        draw.rectangle(bounds, fill=fill)
        x1, y1, x2, y2 = bounds
        draw.text(((x1 + x2) / 2, (y1 + y2) / 2), label, fill=INK, font=area_font, anchor="mm")

    draw.rectangle((left, top, right, bottom), outline=INK, width=4)
    draw.line((cut_x, top, cut_x, bottom), fill=INK, width=3)
    draw.line((left, cut_y, right, cut_y), fill=INK, width=3)

    labels = (
        ((left + cut_x) / 2, top - 28, "a − b"),
        ((cut_x + right) / 2, top - 28, "b"),
        (left - 47, (top + cut_y) / 2, "b"),
        (left - 47, (cut_y + bottom) / 2, "a − b"),
        ((left + right) / 2, bottom + 39, "a"),
    )
    for x, y, label in labels:
        draw.text((x, y), label, fill=INK, font=measure_font, anchor="mm")
    draw.line((left, bottom + 15, right, bottom + 15), fill=INK, width=2)
    for x in (left, right):
        draw.line((x, bottom + 9, x, bottom + 21), fill=INK, width=2)

    image.save(TARGET, lossless=True, method=6)


if __name__ == "__main__":
    main()
