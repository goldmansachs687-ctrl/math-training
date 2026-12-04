"""从第 1 讲的 180 DPI 页面重建原书知识图、六页导航影印和趣味阅读原页。"""
from io import BytesIO
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "_staging/vol1"
OUTPUT = ROOT / "docs/assets/images/vol1/lec01"
# 原页坐标按左、上、右、下排列；None 表示保留整页。
CROPS = [
    ("handout", 6, (158, 1230, 1289, 1533), "handout-knowledge-map"),
    ("handout", 10, (400, 371, 969, 615), "handout-comparison-tree"),
    ("handout", 18, None, "handout-etymology"),
    ("workbook", 4, (247, 970, 777, 1175), "guide-definition-tree"),
    ("workbook", 4, (247, 1172, 888, 1371), "guide-sign-tree"),
    ("workbook", 4, (246, 1520, 914, 1650), "guide-decimal-tree"),
    ("workbook", 5, (422, 601, 1108, 888), "guide-axis-errors"),
    ("workbook", 6, (160, 680, 1095, 806), "guide-absolute-cases"),
]
CROPS += [("workbook", page, None, f"guide-p{page:02d}") for page in range(4, 10)]


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for book, page, box, name in CROPS:
        source = SOURCE / f"lec01_{book}_pages" / f"pdf-{page:03d}.png"
        with Image.open(source) as img:
            if img.size != (1531, 1878):
                raise ValueError(f"{source.name} 尺寸变化，需重新核对裁切范围")
            crop = (img.crop(box) if box else img).convert("RGB")
        for quality in (100, 92, 90, 86, 82, 78, 74, 70, 66, 62):
            buf = BytesIO()
            crop.save(buf, "WEBP", lossless=(quality == 100), quality=quality, method=6)
            if buf.tell() <= 150_000:
                (OUTPUT / f"{name}.webp").write_bytes(buf.getvalue())
                print(f"{name}.webp  {crop.width}×{crop.height}  {buf.tell():,} 字节")
                break
        else:
            raise ValueError(f"{name} 整页需重新分栏裁图以保证清晰度")


if __name__ == "__main__":
    run()
