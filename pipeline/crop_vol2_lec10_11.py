"""导出第 2 期第 10–11 讲的校对页并裁出原图。"""

from crop_vol2_lec01_03 import main


PAGE_RANGES = {
    "lec10": {"handout": range(108, 120), "workbook": range(81, 87)},
    "lec11": {"handout": range(120, 132), "workbook": range(87, 92)},
}


if __name__ == "__main__":
    main(PAGE_RANGES)
