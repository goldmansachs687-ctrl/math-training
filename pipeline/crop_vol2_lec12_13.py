"""导出第 2 期第 12–13 讲校对页，裁出讲义和练习册的原图。"""

from crop_vol2_lec01_03 import main


PAGE_RANGES = {
    "lec12": {"handout": range(132, 142), "workbook": range(92, 96)},
    "lec13": {"handout": range(142, 152), "workbook": range(96, 105)},
}


if __name__ == "__main__":
    main(PAGE_RANGES)
