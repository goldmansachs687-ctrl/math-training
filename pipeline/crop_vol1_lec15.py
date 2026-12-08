"""从已导出的第 15 讲原页裁出题干、知识图和趣味阅读。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1/lec15"

# 每行依次为原书册、PDF 物理页、裁切左上及右下坐标。
# 高度较大的题卡用多个题干条带，保留原题小问而省去答题留白。
REGIONS = {
    "h01": [("handout", 167, (401, 264, 1376, 314)),
            ("handout", 167, (474, 551, 1270, 630)),
            ("handout", 167, (474, 879, 1376, 979))],
    "h02": [("handout", 167, (401, 1240, 1376, 1357))],
    "h03": [("handout", 168, (401, 59, 1376, 173))],
    "h04": [("handout", 168, (401, 475, 1376, 564)),
            ("handout", 168, (474, 843, 1376, 921)),
            ("handout", 168, (474, 1210, 1376, 1290))],
    "h05": [("handout", 169, (401, 56, 1376, 170)),
            ("handout", 169, (474, 588, 1376, 702)),
            ("handout", 169, (474, 1113, 1376, 1214))],
    "h06": [("handout", 170, (401, 58, 1376, 130))],
    "h07": [("handout", 170, (401, 421, 1376, 468)),
            ("handout", 170, (474, 696, 1376, 780))],
    "h08": [("handout", 170, (401, 1198, 1376, 1319))],
    "h09": [("handout", 171, (401, 201, 1376, 318)),
            ("handout", 171, (500, 709, 1376, 828))],
    "h10": [("handout", 171, (401, 1227, 1376, 1305))],
    "h11": [("handout", 172, (401, 58, 1376, 175))],
    "h12": [("handout", 172, (401, 501, 1376, 589)),
            ("handout", 172, (500, 872, 1376, 984))],
    "h13": [("handout", 172, (401, 1281, 1376, 1396)),
            ("handout", 173, (495, 92, 1376, 181))],
    "h14": [("handout", 173, (401, 581, 1376, 702))],
    "h15": [("handout", 173, (401, 1226, 1376, 1350))],
    "w01": [("workbook", 80, (163, 141, 1350, 265))],
    "w02": [("workbook", 80, (163, 566, 1350, 689))],
    "w03": [("workbook", 80, (163, 990, 1372, 1298))],
    "handout-map": [("handout", 166, (164, 1079, 1300, 1535))],
    "handout-equations": [("handout", 174, (166, 153, 1371, 1435))],
}


def read_strip(book, page, box):
    path = SOURCE / f"lec15_{book}_pages" / f"pdf-{page:03d}.png"
    with Image.open(path) as source:
        if source.size != (1531, 1878):
            raise ValueError(f"{path} 的尺寸与已核对的裁切坐标不符")
        return source.crop(box).convert("RGB")


def save_picture(path, strips):
    gap = 10
    width = max(strip.width for strip in strips)
    height = sum(strip.height for strip in strips) + gap * (len(strips) - 1)
    picture = Image.new("RGB", (width, height), "white")
    top = 0
    for strip in strips:
        picture.paste(strip, (0, top))
        top += strip.height + gap

    for quality in (None, 90, 84, 78, 72, 64):
        buffer = BytesIO()
        options = {"lossless": True} if quality is None else {"quality": quality}
        picture.save(buffer, "WEBP", method=6, **options)
        if buffer.tell() <= 150_000:
            path.write_bytes(buffer.getvalue())
            return
    raise ValueError(f"{path} 大于 150 KB")


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name, regions in REGIONS.items():
        save_picture(OUTPUT / f"{name}.webp", [read_strip(*region) for region in regions])


if __name__ == "__main__":
    main()
