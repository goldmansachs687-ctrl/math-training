"""从第 6–8 讲校对用高清页裁出完整题干、图表及原文。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1"
PREVIEW_WIDTH, PREVIEW_HEIGHT = 1100, 1349

# 坐标基于 1100×1349 的对读图。每个区域记录 PDF 物理页码及左、上、右、下。
REGIONS = {
    "lec06": {
        "h01": ("handout", [(69, (283, 270, 989, 330)), (69, (283, 680, 989, 754))]),
        "h02": ("handout", [(70, (283, 255, 989, 292)), (70, (283, 524, 989, 585))]),
        "h03": ("handout", [(70, (283, 870, 989, 956))]),
        "h04": ("handout", [(71, (283, 48, 989, 115)), (71, (283, 320, 989, 353))]),
        "h05": ("handout", [(71, (283, 582, 989, 618))]),
        "h06": ("handout", [(72, (283, 112, 989, 250))]),
        "h07": ("handout", [(72, (283, 665, 989, 733))]),
        "h08": ("handout", [(73, (283, 126, 989, 219))]),
        "h09": ("handout", [(73, (283, 592, 989, 716))]),
        "h10": ("handout", [(74, (283, 50, 989, 116)), (74, (283, 376, 989, 447)), (74, (283, 688, 989, 759))]),
        "h11": ("handout", [(75, (283, 50, 989, 116))]),
        "h12": ("handout", [(75, (283, 299, 989, 365))]),
        "h13": ("handout", [(75, (283, 531, 989, 598))]),
        "w01": ("workbook", [(41, (112, 108, 989, 190))]),
        "w02": ("workbook", [(41, (112, 332, 989, 387))]),
        "w03": ("workbook", [(41, (112, 529, 989, 625))]),
        "w04": ("workbook", [(41, (112, 729, 989, 782))]),
        "w05": ("workbook", [(41, (112, 950, 989, 1056))]),
        "handout-map-68": ("handout", [(68, (115, 770, 931, 1173))]),
        "simplification": ("handout", [(69, (111, 114, 984, 259))]),
        "whole-substitution": ("handout", [(70, (111, 51, 984, 249))]),
        "handout-gauss-76": ("handout", [(76, (111, 145, 988, 1173))]),
    },
    "lec07": {
        "h01": ("handout", [(79, (283, 379, 989, 669))]),
        "h02": ("handout", [(79, (283, 756, 989, 855)), (79, (283, 965, 989, 1005)), (79, (283, 1134, 989, 1178))]),
        "h03": ("handout", [(80, (283, 50, 989, 139)), (80, (283, 293, 989, 327))]),
        "h04": ("handout", [(80, (283, 497, 989, 532)), (80, (283, 667, 989, 706)), (80, (283, 866, 989, 900)), (80, (283, 1043, 989, 1090))]),
        "h05": ("handout", [(81, (283, 50, 989, 167)), (81, (283, 312, 989, 350))]),
        "h06": ("handout", [(81, (283, 520, 989, 564))]),
        "h07": ("handout", [(81, (283, 764, 989, 809)), (81, (283, 944, 989, 987)), (81, (283, 1113, 989, 1190))]),
        "h08": ("handout", [(82, (283, 110, 989, 245))]),
        "h09": ("handout", [(82, (283, 493, 989, 531)), (82, (283, 720, 989, 762))]),
        "h10": ("handout", [(83, (283, 125, 989, 421))]),
        "h11": ("handout", [(83, (283, 668, 989, 710))]),
        "h12": ("handout", [(84, (283, 50, 989, 90)), (84, (283, 322, 989, 376)), (84, (283, 597, 989, 636)), (84, (283, 850, 989, 893))]),
        "h13": ("handout", [(85, (283, 49, 989, 91))]),
        "h14": ("handout", [(85, (283, 299, 989, 357))]),
        "h15": ("handout", [(85, (283, 560, 989, 602))]),
        "h16": ("handout", [(85, (283, 795, 989, 835))]),
        "w01": ("workbook", [(43, (112, 105, 989, 167))]),
        "w02": ("workbook", [(43, (112, 302, 989, 365))]),
        "w03": ("workbook", [(43, (112, 500, 989, 568))]),
        "w04": ("workbook", [(43, (112, 727, 989, 816))]),
        "w05": ("workbook", [(43, (112, 953, 989, 1074))]),
        "handout-map-78": ("handout", [(78, (115, 770, 932, 1171))]),
        "formula-intro": ("handout", [(79, (112, 115, 983, 375))]),
        "handout-hua-86": ("handout", [(86, (111, 144, 988, 1172))]),
    },
    "lec08": {
        "h01": ("handout", [(89, (283, 409, 989, 606))]),
        "h02": ("handout", [(89, (283, 639, 989, 788))]),
        "h03": ("handout", [(89, (283, 810, 989, 852)), (89, (283, 1025, 989, 1067))]),
        "h04": ("handout", [(90, (283, 49, 989, 124))]),
        "h05": ("handout", [(90, (283, 694, 989, 771))]),
        "h06": ("handout", [(91, (283, 50, 989, 142)), (91, (283, 347, 989, 436)), (91, (283, 594, 989, 640))]),
        "h07": ("handout", [(91, (283, 745, 989, 848))]),
        "h08": ("handout", [(92, (283, 49, 989, 156)), (92, (283, 556, 989, 602))]),
        "h09": ("handout", [(93, (283, 125, 989, 171)), (93, (283, 384, 989, 423)), (93, (283, 626, 989, 667))]),
        "h10": ("handout", [(93, (283, 945, 989, 985))]),
        "h11": ("handout", [(94, (283, 50, 989, 90)), (94, (283, 282, 989, 316))]),
        "h12": ("handout", [(94, (283, 494, 989, 535))]),
        "h13": ("handout", [(94, (283, 727, 989, 771))]),
        "h14": ("handout", [(94, (283, 959, 989, 1036))]),
        "w01": ("workbook", [(45, (112, 105, 989, 171)), (45, (112, 296, 989, 340))]),
        "w02": ("workbook", [(45, (112, 500, 989, 560)), (45, (112, 690, 989, 731))]),
        "w03": ("workbook", [(45, (112, 865, 989, 955)), (45, (112, 1074, 989, 1115)), (46, (111, 50, 989, 92))]),
        "w04": ("workbook", [(46, (112, 255, 989, 322))]),
        "w05": ("workbook", [(46, (112, 709, 989, 779))]),
        "handout-map-88": ("handout", [(88, (115, 770, 933, 1171))]),
        "cubic-formulas": ("handout", [(89, (112, 116, 983, 407))]),
        "ternary-square": ("handout", [(90, (112, 480, 983, 689))]),
        "handout-yang-hui-96": ("handout", [(96, (112, 143, 989, 926))]),
    },
}


def crop(lecture, book, page, box):
    source = SOURCE / f"{lecture}_{book}_pages" / f"pdf-{page:03}.png"
    with Image.open(source) as image:
        if image.size != (1531, 1878):
            raise ValueError(f"{source} 的页面尺寸需重新核对裁切坐标")
        sx = image.width / PREVIEW_WIDTH
        sy = image.height / PREVIEW_HEIGHT
        left, top, right, bottom = box
        return image.crop((round(left * sx), round(top * sy), round(right * sx), round(bottom * sy))).convert("RGB")


def join(strips):
    width = max(strip.width for strip in strips)
    height = sum(strip.height for strip in strips) + 10 * (len(strips) - 1)
    image = Image.new("RGB", (width, height), "white")
    offset = 0
    for strip in strips:
        image.paste(strip, (0, offset))
        offset += strip.height + 10
    return image


def write_webp(path, image):
    for quality in (100, 92, 86, 80, 74, 68, 62):
        with BytesIO() as buffer:
            image.save(buffer, "WEBP", lossless=quality == 100, quality=quality, method=6)
            if buffer.tell() <= 150_000:
                path.write_bytes(buffer.getvalue())
                return
    raise ValueError(f"{path} 大于 150 KB")


def main():
    for lecture, regions in REGIONS.items():
        folder = OUTPUT / lecture
        folder.mkdir(parents=True, exist_ok=True)
        for name, (book, boxes) in regions.items():
            strips = [crop(lecture, book, page, box) for page, box in boxes]
            write_webp(folder / f"{name}.webp", join(strips))


if __name__ == "__main__":
    main()
