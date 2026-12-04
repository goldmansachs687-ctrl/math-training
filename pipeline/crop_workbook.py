"""从已导出的 180 DPI 练习册页面逐题裁图，跨页题按原顺序拼接。"""
from pathlib import Path
from PIL import Image

from workbook_advanced import REGIONS as ADVANCED_REGIONS

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "_staging/vol1/lec01_workbook_pages"
OUTPUT = ROOT / "docs/assets/images/vol1/lec01"
# 同一道跨页题使用相同的左右坐标，以保留原版子题缩进。
REGIONS = {
    "w01": [(10, (159, 399, 1360, 536))],
    "w02": [(11, (158, 1180, 1360, 1343)), (12, (158, 72, 1360, 188))],
    "w03": [(16, (208, 65, 917, 148))],
    "w04": [(17, (157, 772, 1373, 1099))],
    "w05": [(18, (157, 64, 1372, 276))],
    "w06": [(18, (157, 497, 1375, 943))],
    "w07": [(10, (157, 162, 1370, 340))],
    "w08": [(10, (157, 635, 1370, 770))],
    "w09": [(10, (157, 869, 1370, 1403))],
    "w10": [(11, (157, 65, 1370, 563))],
    "w11": [(11, (157, 630, 1370, 1049))],
    "w12": [(12, (157, 369, 1370, 531)), (12, (157, 945, 1370, 1044))],
    "w13": [(13, (157, 65, 1370, 248)), (13, (157, 804, 1370, 970))],
    **ADVANCED_REGIONS,
}


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for qid, regions in REGIONS.items():
        strips = []
        for page, box in regions:
            with Image.open(INPUT / f"pdf-{page:03d}.png") as scan:
                if scan.size != (1531, 1878):
                    raise ValueError(f"练习册第 {page} 页尺寸已改变，请重新核定裁切范围。")
                strips.append(scan.crop(box).convert("RGB"))
        result = Image.new("RGB", (max(im.width for im in strips), sum(im.height for im in strips)), "white")
        y = 0
        for strip in strips:
            result.paste(strip, (0, y))
            y += strip.height
        path = OUTPUT / f"{qid}.webp"
        result.save(path, lossless=True, method=6)
        if path.stat().st_size > 150_000:
            raise ValueError(f"{path.name} 超过 150 KB")
        print(f"{qid}  {result.width} × {result.height}  {path.stat().st_size:,} 字节")


if __name__ == "__main__":
    run()
