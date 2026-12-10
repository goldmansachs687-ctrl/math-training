"""按物理页码与比例坐标，从第 3 期原书重建题图、读物和导图。"""

import argparse
import json
from contextlib import ExitStack
from pathlib import Path

import pymupdf
from PIL import Image

from crop_vol2_lec01_03 import REFERENCE_HEIGHT, REFERENCE_WIDTH, combine, save_webp

ROOT = Path(__file__).resolve().parents[1]
SOURCE_NAMES = {
    "handout": "01.初中数学竞赛-第3期（讲义）.PDF",
    "workbook": "05.初中数学竞赛-第3期（练习册）.PDF",
}
PAGE_RANGES = {
    "lec01": {"handout": (5, 17), "workbook": (3, 20)},
    "lec02": {"handout": (18, 33), "workbook": (21, 35)},
    "lec03": {"handout": (34, 45), "workbook": (36, 42)},
    "lec04": {"handout": (46, 55), "workbook": (43, 47)},
    "lec05": {"handout": (56, 71), "workbook": (48, 54)},
    "lec06": {"handout": (72, 83), "workbook": (55, 65)},
    "lec07": {"handout": (84, 93), "workbook": (66, 73)},
}


def crop_lecture(lecture):
    config = ROOT / "pipeline" / f"crops_vol3_{lecture}.json"
    crops = json.loads(config.read_text(encoding="utf-8"))
    destination = ROOT / "docs" / "assets" / "images" / "vol3" / lecture
    destination.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        books = {
            key: stack.enter_context(pymupdf.open(ROOT.parent / filename))
            for key, filename in SOURCE_NAMES.items()
        }
        pages = {}
        for image_name, regions in crops.items():
            if Path(image_name).name != image_name or not regions:
                raise ValueError(f"{lecture} 的裁图编号或坐标不合法：{image_name}")
            strips = []
            for book, number, left, top, right, bottom in regions:
                first, last = PAGE_RANGES[lecture][book]
                if not first <= number <= last:
                    raise ValueError(f"{lecture}/{image_name} 的裁图页码越界：{book} 第 {number} 页")
                if not (0 <= left < right <= REFERENCE_WIDTH and 0 <= top < bottom <= REFERENCE_HEIGHT):
                    raise ValueError(f"{lecture}/{image_name} 的裁图坐标越界：{left, top, right, bottom}")
                key = book, number
                if key not in pages:
                    raster = books[book][number-1].get_pixmap(matrix=pymupdf.Matrix(2.5, 2.5), alpha=False)
                    pages[key] = Image.frombytes("RGB", (raster.width, raster.height), raster.samples)
                page = pages[key]
                bound = (
                    round(left * page.width / REFERENCE_WIDTH),
                    round(top * page.height / REFERENCE_HEIGHT),
                    round(right * page.width / REFERENCE_WIDTH),
                    round(bottom * page.height / REFERENCE_HEIGHT),
                )
                strips.append(page.crop(bound))
            save_webp(destination / f"{image_name}.webp", combine(strips))
    print(f"{lecture} 已生成 {len(crops)} 张原图。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lectures", nargs="*", choices=tuple(PAGE_RANGES))
    for lecture in parser.parse_args().lectures or PAGE_RANGES:
        crop_lecture(lecture)


if __name__ == "__main__":
    main()
