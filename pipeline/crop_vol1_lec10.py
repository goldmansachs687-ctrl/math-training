"""按原书物理页和校对框裁出第 1 期课程原题及讲读插图。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
TARGET = ROOT / "docs/assets/images/vol1/lec10"
CROPS = {'hand-map-106': ('handout', ((106, 120, 771, 926, 1110),)),
 'hand-definition-107': ('handout', ((107, 116, 114, 982, 528),)),
 'hand-common-108': ('handout', ((108, 117, 50, 981, 357),)),
 'hand-formula-108': ('handout', ((108, 117, 849, 981, 1217),)),
 'hand-chen-114': ('handout', ((114, 118, 225, 976, 718),)),
 'h01': ('handout', ((107, 290, 564, 987, 688),)),
 'h02': ('handout', ((107, 290, 798, 987, 895), (107, 341, 994, 987, 1058))),
 'h03': ('handout', ((108, 290, 397, 987, 584),)),
 'h04': ('handout', ((108, 290, 610, 987, 768),)),
 'h05': ('handout', ((109, 289, 55, 986, 420),)),
 'h06': ('handout',
         ((109, 289, 444, 986, 513), (109, 341, 707, 986, 744), (109, 341, 940, 986, 980))),
 'h07': ('handout', ((110, 289, 55, 986, 102),)),
 'h08': ('handout',
         ((110, 289, 269, 986, 338), (110, 341, 535, 986, 569), (110, 341, 770, 986, 807))),
 'h09': ('handout', ((110, 289, 972, 986, 1020),)),
 'h10': ('handout', ((111, 294, 132, 986, 301),)),
 'h11': ('handout', ((111, 294, 423, 986, 518), (111, 367, 638, 986, 724))),
 'h12': ('handout', ((111, 294, 837, 986, 1140),)),
 'h13': ('handout', ((112, 294, 57, 986, 163),)),
 'h14': ('handout', ((112, 294, 509, 986, 641),)),
 'h15': ('handout', ((112, 294, 691, 986, 793),)),
 'h16': ('handout', ((112, 294, 902, 986, 1000), (112, 367, 1120, 986, 1204))),
 'w01': ('workbook', ((52, 118, 97, 985, 160),)),
 'w02': ('workbook', ((52, 118, 270, 985, 332),)),
 'w03': ('workbook', ((52, 118, 465, 985, 546),)),
 'w04': ('workbook', ((52, 118, 714, 985, 775),)),
 'w05': ('workbook', ((52, 118, 939, 985, 1001),))}


def main():
    TARGET.mkdir(parents=True, exist_ok=True)
    for name, (book, regions) in CROPS.items():
        strips = []
        for page, left, top, right, bottom in regions:
            path = SOURCE / f"lec10_{book}_pages" / f"pdf-{page:03d}.png"
            with Image.open(path) as original:
                sx = original.width / 1100
                sy = original.height / 1349
                bounds = (round(left*sx), round(top*sy), round(right*sx), round(bottom*sy))
                strips.append(original.crop(bounds).convert("RGB"))
        width = max(strip.width for strip in strips)
        height = sum(strip.height for strip in strips) + 10*(len(strips)-1)
        picture = Image.new("RGB", (width, height), "white")
        offset = 0
        for strip in strips:
            picture.paste(strip, (0, offset))
            offset += strip.height + 10
        for quality in (100, 92, 86, 80, 72, 64, 56, 48, 40):
            buffer = BytesIO()
            picture.save(buffer, "WEBP", lossless=quality == 100, quality=quality, method=6)
            if buffer.tell() <= 150_000:
                (TARGET / f"{name}.webp").write_bytes(buffer.getvalue())
                break
        else:
            raise ValueError(f"{name} 超出 150 KB")


if __name__ == "__main__":
    main()
