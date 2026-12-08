"""从已经导出的第 5 讲 PDF 原页裁出完整题干、图表及正文。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1/lec05"
PREVIEW_SIZE = (1100, 1349)

# 坐标顺序为左、上、右、下，基准为 1100×1349 校对图。
# 每题的多个区域按小问顺序拼接，保留表格与立方体图。
HANDOUT = {
    "h01": (59, [(285, 263, 987, 300)]),
    "h02": (59, [(285, 596, 987, 896)]),
    "h03": (60, [(285, 664, 987, 748)]),
    "h04": (61, [(285, 60, 987, 99), (342, 373, 987, 412), (342, 687, 987, 739)]),
    "h05": (62, [(285, 59, 987, 101), (342, 230, 987, 271)]),
    "h06": (62, [(285, 439, 987, 518), (342, 647, 987, 701), (342, 824, 987, 881), (342, 1043, 987, 1090)]),
    "h07": (63, [(285, 571, 987, 608)]),
    "h08": (63, [(285, 883, 987, 921)]),
    "h09": (64, [(285, 139, 987, 174)]),
    "h10": (64, [(285, 400, 987, 434)]),
    "h11": (64, [(285, 662, 987, 724)]),
    "h12": (65, [(285, 62, 987, 101), (342, 289, 987, 327), (342, 517, 987, 571)]),
    "h13": (65, [(285, 741, 987, 777)]),
}

WORKBOOK = {
    "w01": (36, [(112, 121, 987, 210), (112, 306, 987, 351), (112, 446, 987, 491)]),
    "w02": (36, [(112, 596, 987, 711)]),
    "w03": (36, [(112, 813, 987, 1006)]),
    "w04": (36, [(112, 1025, 987, 1102)]),
    "w05": (37, [(112, 49, 987, 166)]),
    "w06": (37, [(112, 268, 987, 381)]),
    "w07": (37, [(112, 485, 987, 601)]),
    "w08": (37, [(112, 675, 987, 740)]),
    "w09": (37, [(112, 845, 987, 910)]),
    "w10": (39, [(112, 95, 987, 160)]),
    "w11": (39, [(112, 350, 987, 414)]),
    "w12": (39, [(112, 603, 987, 670)]),
    "w13": (39, [(112, 888, 987, 1033)]),
}

READINGS = {
    "handout-map": ("handout", 58, (118, 768, 933, 1103)),
    "handout-add": ("handout", 59, (115, 112, 982, 230)),
    "handout-powers": ("handout", 60, (115, 50, 982, 643)),
    "handout-division": ("handout", 63, (115, 48, 982, 551)),
    "handout-gauss": ("handout", 66, (118, 150, 976, 1006)),
    "workbook-guide": ("workbook", 35, (115, 48, 983, 1170)),
    "workbook-answers": ("workbook", 38, (115, 48, 890, 556)),
}


def crop(book, page, box):
    path = SOURCE / f"lec05_{book}_pages" / f"pdf-{page:03d}.png"
    with Image.open(path) as original:
        if original.size != (1531, 1878):
            raise ValueError(f"{path.name} 的页面尺寸需重新核对裁切坐标")
        sx = original.width / PREVIEW_SIZE[0]
        sy = original.height / PREVIEW_SIZE[1]
        left, top, right, bottom = box
        bounds = (round(left*sx), round(top*sy), round(right*sx), round(bottom*sy))
        return original.crop(bounds).convert("RGB")


def save(name, picture):
    for quality in (100, 92, 86, 80, 74, 68, 62):
        buffer = BytesIO()
        picture.save(buffer, "WEBP", lossless=quality == 100, quality=quality, method=6)
        if buffer.tell() <= 150_000:
            (OUTPUT / f"{name}.webp").write_bytes(buffer.getvalue())
            return
    raise ValueError(f"{name} 大于 150 KB")


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for book, regions in (("handout", HANDOUT), ("workbook", WORKBOOK)):
        for name, (page, boxes) in regions.items():
            strips = [crop(book, page, box) for box in boxes]
            width = max(strip.width for strip in strips)
            height = sum(strip.height for strip in strips) + 10*(len(strips)-1)
            picture = Image.new("RGB", (width, height), "white")
            offset = 0
            for strip in strips:
                picture.paste(strip, (0, offset))
                offset += strip.height + 10
            save(name, picture)
    for name, (book, page, box) in READINGS.items():
        save(name, crop(book, page, box))


if __name__ == "__main__":
    main()
