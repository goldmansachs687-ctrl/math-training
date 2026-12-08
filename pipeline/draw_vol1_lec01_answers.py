"""绘制第 1 讲例 4 的答案数轴和基础练习 4 的分类表。"""

from fractions import Fraction
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


TARGET = Path(__file__).resolve().parents[1] / "docs/assets/images/vol1/lec01"
PAPER = "#fffefa"
AXIS = "#74857a"
INK = "#192f29"
ACCENT = "#087358"


def font(size):
    for candidate in (
        "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
        "/System/Library/Fonts/STHeiti Medium.ttc",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "NotoSansCJK-Regular.ttc",
    ):
        try:
            return ImageFont.truetype(candidate, size)
        except OSError:
            continue
    raise OSError("需要包含中文的字体以绘制有理数分类表")


def write_number_line():
    image = Image.new("RGB", (820, 172), PAPER)
    draw = ImageDraw.Draw(image)
    labels = font(27)
    axis_y = 88
    origin, unit = 340, 64
    end = origin + 6 * unit + 46
    draw.line((origin - 4 * unit - 32, axis_y, end - 7, axis_y), width=4, fill=AXIS)
    draw.polygon([(end, axis_y), (end - 20, axis_y - 9), (end - 20, axis_y + 9)], fill=AXIS)

    chosen = {-Fraction(7, 2), -Fraction(3, 2), 0, Fraction(1, 2), 4, 5, Fraction(5, 2)}
    for tick in range(-4, 7):
        x = origin + tick * unit
        draw.line((x, axis_y - 7, x, axis_y + 8), width=3, fill=AXIS)
        color = INK if tick in chosen else AXIS
        draw.text((x, axis_y + 24), str(tick).replace("-", "−"), font=labels, fill=color, anchor="mt")
    for value in sorted(chosen):
        x = origin + int(value * unit)
        draw.ellipse((x - 7, axis_y - 7, x + 7, axis_y + 7), fill=ACCENT)

    for value, label in [(-Fraction(7, 2), "−3.5"), (-Fraction(3, 2), "−1.5"),
                         (Fraction(1, 2), "1/2"), (Fraction(5, 2), "2.5")]:
        draw.text((origin + int(value * unit), axis_y - 29), label,
                  font=labels, fill=INK, anchor="mb")
    image.save(TARGET / "answer-h04.webp", lossless=True, method=6)


def write_classification_table():
    headers = ("数", "整数", "分数", "正数", "负整数", "正分数", "非负数", "非负整数")
    rows = (
        ("0", Fraction(0)), ("−1.5", Fraction(-3, 2)), ("1/4", Fraction(1, 4)),
        ("+0.62", Fraction(31, 50)), ("−3", Fraction(-3)),
        ("0.31", Fraction(14, 45)), ("−9/8", Fraction(-9, 8)),
    )
    column, row_height, padding = 112, 52, 18
    left, right = padding, padding + column * len(headers)
    top, bottom = padding, padding + row_height * (len(rows) + 1)
    image = Image.new("RGB", (right + padding, bottom + padding), PAPER)
    draw = ImageDraw.Draw(image)
    labels = font(24)

    draw.rectangle((left, top, right, top + row_height), fill="#e7f2eb")
    for row in range(2, len(rows) + 1, 2):
        y = top + row_height * row
        draw.rectangle((left, y, right, y + row_height), fill="#f2f7f2")
    for index in range(len(headers) + 1):
        x = left + column * index
        draw.line((x, top, x, bottom), width=2, fill="#c3d0c5")
    for index in range(len(rows) + 2):
        y = top + row_height * index
        draw.line((left, y, right, y), width=2, fill="#c3d0c5")
    for index, label in enumerate(headers):
        draw.text((left + column * index + column // 2, top + row_height // 2),
                  label, font=labels, fill=INK, anchor="mm")

    for index, (label, value) in enumerate(rows, 1):
        center_x, center_y = left + column // 2, top + row_height * index + row_height // 2
        draw.text((center_x, center_y), label, font=labels, fill=INK, anchor="mm")
        if index == 6:
            dot_x = center_x + (labels.getlength(label) - labels.getlength("1")) / 2
            draw.ellipse((dot_x - 2, center_y - 17, dot_x + 2, center_y - 13), fill=INK)

        integer = value.denominator == 1
        memberships = (integer, not integer, value > 0, integer and value < 0,
                       not integer and value > 0, value >= 0, integer and value >= 0)
        for cell, belongs in enumerate(memberships, 1):
            if belongs:
                x = center_x + column * cell
                draw.line([(x - 9, center_y), (x - 2, center_y + 7), (x + 11, center_y - 8)],
                          width=5, fill=ACCENT, joint="curve")
    image.save(TARGET / "answer-w09.webp", lossless=True, method=6)


if __name__ == "__main__":
    write_number_line()
    write_classification_table()
