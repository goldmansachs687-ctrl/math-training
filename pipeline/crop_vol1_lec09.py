"""按原书物理页和校对框裁出第 1 期课程原题及讲读插图。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
TARGET = ROOT / "docs/assets/images/vol1/lec09"
CROPS = {'hand-map-98': ('handout', ((98, 120, 770, 930, 1110),)),
 'hand-identities-99': ('handout', ((99, 119, 111, 983, 298),)),
 'hand-completion-100': ('handout', ((100, 119, 962, 981, 1150),)),
 'hand-euler-104': ('handout', ((104, 120, 191, 976, 810),)),
 'h01': ('handout', ((99, 292, 363, 989, 434),)),
 'h02': ('handout', ((99, 292, 631, 989, 706),)),
 'h03': ('handout', ((99, 292, 899, 989, 964),)),
 'h04': ('handout', ((100, 291, 57, 989, 104),)),
 'h05': ('handout', ((100, 291, 467, 989, 534),)),
 'h06': ('handout', ((101, 290, 56, 989, 104),)),
 'h07': ('handout', ((101, 290, 299, 989, 343),)),
 'h08': ('handout', ((101, 290, 538, 989, 585),)),
 'h09': ('handout', ((101, 290, 777, 989, 824),)),
 'h10': ('handout', ((101, 290, 1014, 989, 1060),)),
 'h11': ('handout', ((102, 293, 134, 989, 180),)),
 'h12': ('handout', ((102, 293, 382, 989, 427),)),
 'h13': ('handout', ((102, 293, 633, 989, 720),)),
 'h14': ('handout', ((102, 293, 928, 989, 997),)),
 'h15': ('handout', ((103, 293, 57, 989, 100),)),
 'h16': ('handout', ((103, 293, 411, 989, 508),)),
 'h17': ('handout', ((103, 293, 763, 989, 804),)),
 'w01': ('workbook', ((48, 119, 96, 987, 188),)),
 'w02': ('workbook', ((48, 119, 494, 987, 554),)),
 'w03': ('workbook', ((48, 119, 863, 987, 937),)),
 'w04': ('workbook', ((49, 117, 51, 984, 136),)),
 'w05': ('workbook', ((49, 117, 360, 984, 420),)),
 'w06': ('workbook', ((49, 117, 806, 984, 994),)),
 'w07': ('workbook', ((50, 117, 50, 984, 110),)),
 'w08': ('workbook', ((50, 117, 414, 984, 506),)),
 'w09': ('workbook', ((50, 117, 810, 984, 901),))}


def main():
    TARGET.mkdir(parents=True, exist_ok=True)
    for name, (book, regions) in CROPS.items():
        strips = []
        for page, left, top, right, bottom in regions:
            path = SOURCE / f"lec09_{book}_pages" / f"pdf-{page:03d}.png"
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
