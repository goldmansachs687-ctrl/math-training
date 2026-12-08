"""按原书物理页和校对框裁出第 1 期课程原题及讲读插图。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
TARGET = ROOT / "docs/assets/images/vol1/lec11"
CROPS = {'hand-map-118': ('handout', ((118, 119, 769, 930, 1110),)),
 'hand-eliminate-121': ('handout', ((121, 119, 53, 982, 946),)),
 'hand-cramer-130': ('handout', ((130, 118, 218, 976, 1032),)),
 'work-equality-54': ('workbook', ((54, 119, 164, 979, 546),)),
 'work-linear-54': ('workbook', ((54, 119, 572, 982, 1218),)),
 'work-linear-55': ('workbook', ((55, 193, 50, 978, 171),)),
 'work-system-55': ('workbook', ((55, 119, 201, 982, 471),)),
 'work-key-58': ('workbook', ((58, 119, 49, 976, 497),)),
 'h01': ('handout',
         ((119, 290, 182, 985, 273), (119, 340, 448, 985, 506), (119, 340, 687, 985, 741))),
 'h02': ('handout', ((119, 290, 923, 985, 1011), (120, 350, 56, 985, 120))),
 'h03': ('handout',
         ((120, 289, 291, 985, 379),
          (120, 340, 544, 985, 610),
          (120, 340, 768, 985, 832),
          (120, 340, 995, 985, 1060))),
 'h04': ('handout',
         ((122, 289, 54, 986, 158), (122, 343, 348, 986, 455), (122, 343, 657, 986, 786))),
 'h05': ('handout', ((123, 290, 55, 987, 153), (123, 287, 519, 987, 583))),
 'h06': ('handout',
         ((124, 290, 118, 988, 214), (124, 343, 431, 988, 525), (124, 343, 807, 988, 871))),
 'h07': ('handout', ((125, 290, 56, 988, 216), (125, 342, 544, 988, 737))),
 'h08': ('handout',
         ((126, 293, 132, 986, 195), (126, 370, 422, 986, 473), (126, 370, 675, 986, 726))),
 'h09': ('handout', ((126, 293, 955, 986, 1024), (127, 354, 58, 990, 114))),
 'h10': ('handout', ((127, 293, 430, 985, 518), (127, 370, 720, 985, 779))),
 'h11': ('handout',
         ((127, 293, 970, 987, 1074), (128, 358, 59, 987, 164), (128, 358, 363, 987, 470))),
 'h12': ('handout', ((128, 294, 668, 988, 739),)),
 'h13': ('handout',
         ((128, 294, 932, 988, 1028), (129, 358, 55, 988, 157), (129, 358, 489, 988, 579))),
 'h14': ('handout', ((129, 294, 802, 988, 962),)),
 'w01': ('workbook', ((56, 119, 123, 988, 236),)),
 'w02': ('workbook', ((56, 119, 361, 988, 508),)),
 'w03': ('workbook', ((56, 119, 624, 988, 791),)),
 'w04': ('workbook', ((56, 119, 910, 988, 1031),)),
 'w05': ('workbook', ((57, 119, 49, 988, 211),)),
 'w06': ('workbook', ((57, 119, 276, 988, 339),)),
 'w07': ('workbook', ((57, 119, 397, 988, 459),)),
 'w08': ('workbook', ((57, 119, 518, 988, 628),)),
 'w09': ('workbook', ((57, 119, 722, 988, 842),)),
 'w10': ('workbook', ((57, 119, 889, 988, 1040),)),
 'w11': ('workbook', ((59, 119, 98, 987, 289),)),
 'w12': ('workbook', ((59, 119, 684, 987, 758), (59, 153, 887, 987, 952))),
 'w13': ('workbook',
         ((60, 119, 49, 987, 125),
          (60, 154, 254, 987, 306),
          (60, 154, 426, 987, 481),
          (60, 154, 599, 987, 656))),
 'w14': ('workbook', ((60, 119, 809, 987, 889), (60, 154, 1010, 987, 1063))),
 'w15': ('workbook',
         ((61, 119, 49, 987, 170),
          (61, 154, 284, 987, 389),
          (61, 154, 536, 987, 607),
          (61, 154, 747, 987, 823))),
 'w16': ('workbook', ((61, 119, 966, 987, 1055), (62, 154, 49, 987, 116))),
 'w17': ('workbook', ((62, 119, 265, 987, 358),)),
 'w18': ('workbook', ((62, 119, 499, 987, 624), (62, 154, 773, 987, 993)))}


def main():
    TARGET.mkdir(parents=True, exist_ok=True)
    for name, (book, regions) in CROPS.items():
        strips = []
        for page, left, top, right, bottom in regions:
            path = SOURCE / f"lec11_{book}_pages" / f"pdf-{page:03d}.png"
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
