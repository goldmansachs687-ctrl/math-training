"""从 180 DPI 页面裁出完整题干，拼接同一题的各小问以去掉答题留白。"""
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1/lec01_handout_pages"
OUTPUT = ROOT / "docs/assets/images/vol1/lec01"

# 纵坐标以宽 820 的校对图为准；输出从原始像素截取，保持扫描精度。
REGIONS = [
    (7, [(140,202),(367,410),(573,614)]),
    (8, [(47,99),(424,457)]),
    (9, [(47,99),(281,320),(484,514)]),
    (10, [(350,387),(447,570),(587,625),(727,873)]),
    (11, [(48,248),(268,367),(442,523),(599,645)]),
    (12, [(46,126),(289,329)]),
    (12, [(575,714),(729,794)]),
    (13, [(45,78),(195,266),(363,443)]),
    (13, [(547,756)]),
    (14, [(103,166),(286,318),(456,487)]),
    (14, [(631,666),(773,812)]),
    (15, [(47,139),(159,291),(311,394)]),
    (15, [(455,675),(695,755),(771,837)]),
    (16, [(47,159),(291,380)]),
    (16, [(448,600)]),
]


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for number, (page, intervals) in enumerate(REGIONS, 1):
        with Image.open(SOURCE / f"pdf-{page:03d}.png") as source:
            scale = source.width / 820
            strips = [source.crop(tuple(round(v*scale) for v in (216, top, 734, bottom))).convert("RGB")
                      for top, bottom in intervals]
        img = Image.new("RGB", (strips[0].width, sum(x.height for x in strips)+10*(len(strips)-1)), "white")
        y = 0
        for strip in strips:
            img.paste(strip, (0,y))
            y += strip.height + 10
        path = OUTPUT / f"h{number:02d}.webp"
        for quality in (92, 86, 80, 73):
            img.save(path, quality=quality, method=6)
            if path.stat().st_size <= 150_000:
                break
        else:
            raise ValueError(f"切图超过 150 KB：{path}")
        print(f"{path.name}  {img.width}×{img.height}  {path.stat().st_size} B")


if __name__ == "__main__":
    run()
