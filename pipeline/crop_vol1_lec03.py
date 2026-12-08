"""按第 3 讲校对图坐标，从本机 180 DPI 原页重建学生版配图。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1/lec03"
PREVIEW_SIZE = (1100, 1349)
PAGE_SIZE = (1531, 1878)

# 题图逐小问切片，拼接时保留原题号、选项及题设数轴。
HANDOUT = {
    "h01": (33, [(415, 568), (609, 690), (730, 808), (850, 951)]),
    "h02": (34, [(63, 99), (214, 315), (397, 464), (605, 683)]),
    "h03": (34, [(820, 873), (983, 1018)]),
    "h04": (35, [(62, 117), (340, 394), (641, 743)]),
    "h05": (36, [(122, 275), (462, 560), (773, 872)]),
    "h06": (37, [(63, 100), (206, 262), (391, 491), (648, 739)]),
    "h07": (37, [(905, 952)]),
    "h08": (38, [(122, 158), (321, 353), (518, 553), (717, 751)]),
    "h09": (38, [(947, 984)]),
    "h10": (39, [(139, 315), (422, 484), (590, 657), (759, 851)]),
    "h11": (39, [(965, 1001)]),
    "h12": (40, [(64, 98)]),
    "h13": (40, [(241, 464), (607, 691), (827, 909)]),
    "h14": (41, [(64, 98)]),
    "h15": (41, [(521, 564)]),
}
WORKBOOK = {
    "w01": (29, [(97, 160)]),
    "w02": (29, [(351, 418)]),
    "w03": (29, [(577, 658), (851, 904)]),
    "w04": (30, [(52, 112)]),
    "w05": (30, [(363, 424)]),
    "w06": (30, [(701, 764)]),
}
READINGS = {
    "handout-map": (32, (116, 775, 930, 1183)),
    "handout-guide": (33, (113, 111, 988, 399)),
    "handout-unsigned": (42, (119, 51, 1026, 837)),
}


def crop(book, page, box):
    path = SOURCE / f"lec03_{book}_pages" / f"pdf-{page:03d}.png"
    with Image.open(path) as original:
        if original.size != PAGE_SIZE:
            raise ValueError(f"{path.name} 尺寸变化，需重新校对裁图")
        bounds = tuple(
            round(coord * PAGE_SIZE[i % 2] / PREVIEW_SIZE[i % 2])
            for i, coord in enumerate(box)
        )
        return original.crop(bounds).convert("RGB")


def save(name, picture):
    for quality in (100, 92, 86, 80, 74, 68, 62):
        buffer = BytesIO()
        picture.save(buffer, "WEBP", lossless=quality == 100, quality=quality, method=6)
        if buffer.tell() <= 150_000:
            (OUTPUT / f"{name}.webp").write_bytes(buffer.getvalue())
            return
    raise ValueError(f"{name} 超过 150 KB")


def paste_question(book, name, page, intervals, left):
    strips = [crop(book, page, (left, top, 989, bottom)) for top, bottom in intervals]
    gap = 12
    canvas = Image.new(
        "RGB",
        (strips[0].width, sum(strip.height for strip in strips) + gap * (len(strips) - 1)),
        "white",
    )
    top = 0
    for strip in strips:
        canvas.paste(strip, (0, top))
        top += strip.height + gap
    save(name, canvas)


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name, (page, intervals) in HANDOUT.items():
        paste_question("handout", name, page, intervals, 285)
    for name, (page, intervals) in WORKBOOK.items():
        paste_question("workbook", name, page, intervals, 111)
    for name, (page, box) in READINGS.items():
        save(name, crop("handout", page, box))


if __name__ == "__main__":
    run()
