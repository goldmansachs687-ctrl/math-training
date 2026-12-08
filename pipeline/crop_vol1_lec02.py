"""从第 2 讲经校对的 180 DPI 页面裁图，保留题号、各小问和原书图表。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1/lec02"
PREVIEW_SIZE = (1038, 1350)
PAGE_SIZE = (1531, 1992)

# 区间为校对图上的 (PDF 页码, 上边, 下边)。跨页题按原书顺序拼接。
HANDOUT = {
    "h01": [(21, 396, 433), (21, 587, 626), (21, 750, 790), (21, 912, 965)],
    "h02": [(22, 136, 218), (22, 432, 482), (22, 666, 715), (22, 900, 950)],
    "h03": [(23, 136, 175), (23, 567, 605)],
    "h04": [(24, 345, 429), (24, 450, 491), (24, 511, 579), (24, 608, 649)],
    "h05": [(24, 675, 804), (24, 932, 995), (24, 1016, 1049), (24, 1071, 1144)],
    "h06": [(25, 942, 976)],
    "h07": [(26, 140, 216), (26, 536, 587)],
    "h08": [(27, 210, 244)],
    "h09": [(27, 407, 486)],
    "h10": [(27, 621, 684)],
    "h11": [(27, 843, 878)],
    "h12": [(28, 137, 202)],
    "h13": [(28, 365, 401)],
    "h14": [(28, 559, 638)],
    "h15": [(28, 752, 831)],
}

WORKBOOK = {
    "w01": [(22, 191, 415)],
    "w02": [(22, 546, 641), (22, 723, 755), (22, 833, 867)],
    "w03": [(22, 946, 1036), (22, 1082, 1121), (23, 124, 164), (23, 231, 273)],
    "w04": [(23, 375, 456), (23, 504, 551), (23, 602, 642)],
    "w05": [(23, 694, 748)],
    "w06": [(23, 799, 855)],
    "w07": [(23, 906, 969)],
    "w08": [(23, 1095, 1163)],
    "w09": [(25, 170, 251)],
    "w10": [(25, 625, 757)],
    "w11": [(26, 126, 182), (26, 362, 396), (26, 602, 635), (26, 844, 878)],
}

READINGS = {
    "handout-map": ("handout", 20, (110, 810, 880, 1124)),
    "handout-guide1": ("handout", 21, (111, 184, 927, 379)),
    "handout-guide2": ("handout", 24, (111, 125, 927, 324)),
    "handout-guide3": ("handout", 25, (111, 125, 927, 923)),
    "handout-real-numbers": ("handout", 30, (110, 115, 972, 1223)),
    "workbook-guide20": ("workbook", 20, (111, 123, 926, 1164)),
    "workbook-guide21": ("workbook", 21, (111, 122, 926, 376)),
    "workbook-answers": ("workbook", 24, (110, 125, 924, 425)),
    "workbook-manual-root": ("workbook", 27, (110, 123, 927, 1224)),
}


def crop(book, page, box):
    path = SOURCE / f"lec02_{book}_pages" / f"pdf-{page:03d}.png"
    with Image.open(path) as page_image:
        if page_image.size != PAGE_SIZE:
            raise ValueError(f"{path.name} 尺寸变化，需要重新检查裁切区域")
        left, top, right, bottom = box
        sx, sy = PAGE_SIZE[0] / PREVIEW_SIZE[0], PAGE_SIZE[1] / PREVIEW_SIZE[1]
        bounds = (round(left * sx), round(top * sy), round(right * sx), round(bottom * sy))
        return page_image.crop(bounds).convert("RGB")


def save(name, picture):
    for quality in (100, 92, 86, 80, 74, 68, 62):
        bits = BytesIO()
        picture.save(bits, "WEBP", lossless=quality == 100, quality=quality, method=6)
        if bits.tell() <= 150_000:
            (OUTPUT / f"{name}.webp").write_bytes(bits.getvalue())
            return
    raise ValueError(f"{name} 超过 150 KB")


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for book, regions, left in (
        ("handout", HANDOUT, 270),
        ("workbook", WORKBOOK, 108),
    ):
        for name, intervals in regions.items():
            strips = [crop(book, page, (left, top, 925, bottom)) for page, top, bottom in intervals]
            gap = 12
            picture = Image.new(
                "RGB", (strips[0].width, sum(strip.height for strip in strips) + gap * (len(strips) - 1)),
                "white",
            )
            y = 0
            for strip in strips:
                picture.paste(strip, (0, y))
                y += strip.height + gap
            save(name, picture)

    for name, (book, page, box) in READINGS.items():
        save(name, crop(book, page, box))


if __name__ == "__main__":
    run()
