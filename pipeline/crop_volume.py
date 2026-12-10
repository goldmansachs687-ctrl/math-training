"""按页码和 1100×1349 比例坐标重建原书图像。"""

import argparse
import json
import re
from contextlib import ExitStack
from pathlib import Path

import pymupdf
from PIL import Image

from crop_vol2_lec01_03 import REFERENCE_HEIGHT, REFERENCE_WIDTH, combine, save_webp

ROOT = Path(__file__).resolve().parents[1]


def read_spec(volume):
    if not re.fullmatch(r"vol[0-9]+[a-z]?", volume):
        raise ValueError("期数编号不合法")
    spec = ROOT / "pipeline" / f"source_{volume}.json"
    return json.loads(spec.read_text(encoding="utf-8"))


def crop_lecture(volume, lecture, spec):
    section = spec["lectures"][lecture]
    index = ROOT / "pipeline" / f"crops_{volume}_{lecture}.json"
    crops = json.loads(index.read_text(encoding="utf-8"))
    destination = ROOT / "docs" / "assets" / "images" / volume / lecture
    destination.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        books = {
            key: stack.enter_context(pymupdf.open(ROOT.parent / filename))
            for key, filename in spec["books"].items()
        }
        pages = {}
        for image_name, regions in crops.items():
            if not re.fullmatch(r"[a-z0-9_-]+", image_name) or not regions:
                raise ValueError(f"{volume}/{lecture}/{image_name} 的裁图编号或坐标不合法")
            strips = []
            for book, number, left, top, right, bottom in regions:
                first, last = section["pages"][book]
                if not first <= number <= last:
                    raise ValueError(f"{volume}/{lecture}/{image_name} 的裁图页码越界：{book} 第 {number} 页")
                if not (0 <= left < right <= REFERENCE_WIDTH and 0 <= top < bottom <= REFERENCE_HEIGHT):
                    raise ValueError(f"{volume}/{lecture}/{image_name} 的裁图坐标越界：{left, top, right, bottom}")
                key = book, number
                if key not in pages:
                    raster = books[book][number - 1].get_pixmap(matrix=pymupdf.Matrix(2.5, 2.5), alpha=False)
                    pages[key] = Image.frombytes("RGB", (raster.width, raster.height), raster.samples)
                page = pages[key]
                bounds = (
                    round(left * page.width / REFERENCE_WIDTH),
                    round(top * page.height / REFERENCE_HEIGHT),
                    round(right * page.width / REFERENCE_WIDTH),
                    round(bottom * page.height / REFERENCE_HEIGHT),
                )
                strips.append(page.crop(bounds))
            save_webp(destination / f"{image_name}.webp", combine(strips))
    print(f"{volume}/{lecture} 已生成 {len(crops)} 张原图。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("volume", help="期数编号，例如 vol4a")
    parser.add_argument("lectures", nargs="*", help="讲次编号，例如 lec01")
    args = parser.parse_args()
    spec = read_spec(args.volume)
    for lecture in args.lectures or spec["lectures"]:
        crop_lecture(args.volume, lecture, spec)


if __name__ == "__main__":
    main()
