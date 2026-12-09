"""导出第 2 期第 7–9 讲的校对页并裁出原图。"""

from crop_vol2_lec01_03 import main


PAGE_RANGES = {
    "lec07": {"handout": range(74, 84), "workbook": range(48, 61)},
    "lec08": {"handout": range(84, 94), "workbook": range(61, 68)},
    "lec09": {"handout": range(94, 108), "workbook": range(68, 81)},
}


if __name__ == "__main__":
    main(PAGE_RANGES)
