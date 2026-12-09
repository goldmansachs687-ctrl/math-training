"""导出第 2 期原书校对页，并按逐题复核的坐标生成 WebP。"""

import argparse
import json
import re
from io import BytesIO
from pathlib import Path

import pymupdf
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
STAGING = ROOT / "_staging" / "vol2"
ASSETS = ROOT / "docs" / "assets" / "images" / "vol2"
REFERENCE_WIDTH = 1100
REFERENCE_HEIGHT = 1349
MAX_BYTES = 150_000
SOURCE_NAMES = {
    "handout": "02.初中数学竞赛-第2期【一手资源wen258292】（讲义）.PDF",
    "workbook": "01.初中数学竞赛-第2期（练习册）.PDF",
}
PAGE_RANGES = {
    "lec01": {"handout": range(6, 20), "workbook": range(3, 14)},
    "lec02": {"handout": range(20, 30), "workbook": range(14, 19)},
    "lec03": {"handout": range(30, 40), "workbook": range(19, 24)},
}


def page_path(book, number):
    return STAGING / book / f"pdf-{number:03}.png"


def export_pages(lectures, page_ranges=PAGE_RANGES):
    for book, filename in SOURCE_NAMES.items():
        (STAGING / book).mkdir(parents=True, exist_ok=True)
        with pymupdf.open(ROOT.parent / filename) as document:
            for lecture in lectures:
                for number in page_ranges[lecture][book]:
                    page = document[number - 1]
                    page.get_pixmap(matrix=pymupdf.Matrix(2.5, 2.5), alpha=False).save(
                        page_path(book, number)
                    )


def crop_region(lecture, region, page_ranges=PAGE_RANGES):
    book, number, left, top, right, bottom = region
    if number not in page_ranges[lecture].get(book, ()):
        raise ValueError(f"{lecture} 裁图来源越界：{book} 第 {number} 页")
    if not (0 <= left < right <= REFERENCE_WIDTH and 0 <= top < bottom <= REFERENCE_HEIGHT):
        raise ValueError(f"{lecture} 裁图坐标越界：{region}")
    with Image.open(page_path(book, number)) as page:
        box = (
            round(left * page.width / REFERENCE_WIDTH),
            round(top * page.height / REFERENCE_HEIGHT),
            round(right * page.width / REFERENCE_WIDTH),
            round(bottom * page.height / REFERENCE_HEIGHT),
        )
        return page.crop(box).convert("RGB")


def combine(strips):
    if len(strips) == 1:
        return strips[0]
    gap = 12
    width = max(strip.width for strip in strips)
    height = sum(strip.height for strip in strips) + gap * (len(strips) - 1)
    combined = Image.new("RGB", (width, height), "white")
    top = 0
    for strip in strips:
        combined.paste(strip, (0, top))
        top += strip.height + gap
    return combined


def save_webp(path, picture):
    for scale in (1, 0.9, 0.8, 0.7):
        scaled = picture
        if scale != 1:
            size = (round(picture.width * scale), round(picture.height * scale))
            scaled = picture.resize(size, Image.Resampling.LANCZOS)
        for quality in (100, 92, 84, 76, 68):
            with BytesIO() as output:
                scaled.save(output, "WEBP", quality=quality, method=6, lossless=quality == 100)
                if output.tell() <= MAX_BYTES:
                    path.write_bytes(output.getvalue())
                    return
    raise ValueError(f"{path.name} 无法压至 {MAX_BYTES:,} 字节以内")


def crop_lecture(lecture, page_ranges=PAGE_RANGES):
    spec = Path(__file__).with_name(f"crops_vol2_{lecture}.json")
    crops = json.loads(spec.read_text(encoding="utf-8"))
    destination = ASSETS / lecture
    destination.mkdir(parents=True, exist_ok=True)
    for stem, regions in crops.items():
        if not re.fullmatch(r"[a-z0-9_-]+", stem) or not regions:
            raise ValueError(f"{lecture} 裁图名称或来源无效：{stem}")
        picture = combine([crop_region(lecture, region, page_ranges) for region in regions])
        save_webp(destination / f"{stem}.webp", picture)
    print(f"{lecture} 已生成 {len(crops)} 张原图。")


def main(page_ranges=PAGE_RANGES):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lectures", metavar="讲次", nargs="*", choices=tuple(page_ranges))
    parser.add_argument("--export-only", action="store_true", help="仅导出校对页")
    args = parser.parse_args()
    lectures = args.lectures or tuple(page_ranges)
    export_pages(lectures, page_ranges)
    if not args.export_only:
        for lecture in lectures:
            crop_lecture(lecture, page_ranges)


if __name__ == "__main__":
    main()
