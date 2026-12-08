"""从第 4 讲的 180 DPI 暂存页裁出原题及原文图。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1/lec04"
PREVIEW_WIDTH = 1100

# 每项为校对图上的边界。只拼接题干和小问，去除原页上的答题留白。
HANDOUT = {
    "h01": (45, [(289, 329), (602, 634), (941, 976)]),
    "h02": (46, [(66, 524)]),
    "h03": (47, [(66, 98), (289, 322), (516, 548), (769, 802)]),
    "h04": (48, [(123, 159), (294, 328)]),
    "h05": (48, [(502, 554), (695, 730), (864, 898), (1034, 1066)]),
    "h06": (49, [(65, 99), (291, 324), (518, 549)]),
    "h07": (49, [(752, 783), (972, 1006)]),
    "h08": (50, [(65, 99), (291, 323)]),
    "h09": (50, [(524, 581), (856, 893)]),
    "h10": (51, [(140, 171), (450, 481), (649, 709), (874, 933)]),
    "h11": (52, [(65, 127)]),
    "h12": (52, [(292, 676)]),
    "h13": (52, [(722, 853), (880, 919)]),
    "h14": (53, [(65, 99), (263, 295)]),
    "h15": (53, [(488, 521)]),
    "h16": (53, [(684, 718), (967, 1001)]),
}

WORKBOOK = {
    "w01": (32, [(101, 185)]),
    "w02": (32, [(387, 447)]),
    "w03": (32, [(785, 875)]),
    "w04": (33, [(50, 110)]),
    "w05": (33, [(193, 280)]),
    "w06": (33, [(390, 451)]),
    "w07": (33, [(644, 729), (810, 845), (922, 956), (1037, 1071)]),
}

READINGS = {
    "handout-map": (44, (120, 766, 932, 1096)),
    "handout-guide": (45, (118, 111, 983, 261)),
    "handout-math-crisis-a": (54, (125, 182, 977, 708)),
    "handout-math-crisis-b": (54, (125, 726, 977, 1160)),
}


def crop(book, page, bounds):
    path = SOURCE / f"lec04_{book}_pages" / f"pdf-{page:03d}.png"
    with Image.open(path) as source:
        ratio = source.width / PREVIEW_WIDTH
        scaled = tuple(round(value * ratio) for value in bounds)
        if scaled[2] > source.width or scaled[3] > source.height:
            raise ValueError(f"{path.name} 裁切范围超出原页")
        return source.crop(scaled).convert("RGB")


def save(name, picture):
    for quality in (100, 92, 86, 80, 74, 68, 62):
        buffer = BytesIO()
        picture.save(buffer, "WEBP", lossless=quality == 100, quality=quality, method=6)
        if buffer.tell() <= 150_000:
            (OUTPUT / f"{name}.webp").write_bytes(buffer.getvalue())
            return
    raise ValueError(f"{name} 超过 150 KB")


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for book, regions, left in (
        ("handout", HANDOUT, 282),
        ("workbook", WORKBOOK, 116),
    ):
        for name, (page, intervals) in regions.items():
            strips = [crop(book, page, (left, top, 988, bottom)) for top, bottom in intervals]
            gap = 12
            height = sum(strip.height for strip in strips) + gap * (len(strips) - 1)
            picture = Image.new("RGB", (strips[0].width, height), "white")
            y = 0
            for strip in strips:
                picture.paste(strip, (0, y))
                y += strip.height + gap
            save(name, picture)
    for name, (page, bounds) in READINGS.items():
        save(name, crop("handout", page, bounds))


if __name__ == "__main__":
    run()
