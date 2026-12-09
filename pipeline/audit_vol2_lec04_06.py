"""核查第 2 期前两批课程的原书、题库和发布副本。"""

from audit_vol2_lec01_03 import SOURCE_COUNTS, main


# 教材页码及题量来自两册独立逐页清点，末两列为题卡数和拆问数。
SECOND_BATCH = {
    "lec04": {"handout": (40, 50, 15, 15), "workbook": (24, 28, 13, 14)},
    "lec05": {"handout": (52, 63, 17, 24), "workbook": (29, 41, 19, 32)},
    "lec06": {"handout": (64, 73, 16, 18), "workbook": (42, 47, 11, 13)},
}


if __name__ == "__main__":
    main(SOURCE_COUNTS | SECOND_BATCH)
