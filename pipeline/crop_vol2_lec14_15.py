"""导出第 2 期第 14–15 讲的校对页并裁出原图。"""

from crop_vol2_lec01_03 import main


PAGE_RANGES = {
    "lec14": {"handout": range(152, 162), "workbook": range(105, 111)},
    "lec15": {"handout": range(162, 172), "workbook": range(111, 117)},
}


if __name__ == "__main__":
    main(PAGE_RANGES)
