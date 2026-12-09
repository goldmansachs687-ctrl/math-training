"""导出第 2 期第 4–6 讲的校对页并裁出原图。"""

from crop_vol2_lec01_03 import main


PAGE_RANGES = {
    "lec04": {"handout": range(40, 51), "workbook": range(24, 29)},
    "lec05": {"handout": range(52, 64), "workbook": range(29, 42)},
    "lec06": {"handout": range(64, 74), "workbook": range(42, 48)},
}


if __name__ == "__main__":
    main(PAGE_RANGES)
