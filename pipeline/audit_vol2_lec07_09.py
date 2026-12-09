"""核查第 2 期前三批课程的原书、题库和发布副本。"""

from audit_vol2_lec01_03 import SOURCE_COUNTS, main
from audit_vol2_lec04_06 import SECOND_BATCH


# 教材页码及题量来自两册独立逐页清点，末两列为题卡数和拆问数。
THIRD_BATCH = {
    "lec07": {"handout": (74, 83, 14, 26), "workbook": (48, 60, 22, 31)},
    "lec08": {"handout": (84, 93, 17, 21), "workbook": (61, 67, 11, 14)},
    "lec09": {"handout": (94, 107, 16, 28), "workbook": (68, 80, 24, 38)},
}


if __name__ == "__main__":
    main(SOURCE_COUNTS | SECOND_BATCH | THIRD_BATCH)
