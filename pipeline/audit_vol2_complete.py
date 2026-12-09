"""复核第 2 期 15 讲的原书清点、题库与发布副本。"""

from audit_vol2_lec01_03 import DOCS, SOURCE_COUNTS, main, read_json
from audit_vol2_lec04_06 import SECOND_BATCH
from audit_vol2_lec07_09 import THIRD_BATCH


# 物理首尾页、原题卡数、按原题编号拆分的小问数，均按两册逐页核对。
# 同一编号中的多个算式或填空由各讲逐题验算脚本另外校验。
FINAL_BATCH = {
    "lec10": {"handout": (108, 119, 15, 23), "workbook": (81, 86, 12, 15)},
    "lec11": {"handout": (120, 131, 16, 23), "workbook": (87, 91, 13, 14)},
    "lec12": {"handout": (132, 141, 15, 19), "workbook": (92, 95, 10, 12)},
    "lec13": {"handout": (142, 151, 14, 16), "workbook": (96, 104, 21, 24)},
    "lec14": {"handout": (152, 161, 17, 22), "workbook": (105, 110, 11, 15)},
    "lec15": {"handout": (162, 171, 14, 21), "workbook": (111, 116, 14, 15)},
}


if __name__ == "__main__":
    main(SOURCE_COUNTS | SECOND_BATCH | THIRD_BATCH | FINAL_BATCH)
    manifest = read_json(DOCS / "data" / "manifest.json")
    volume = next(volume for volume in manifest["volumes"] if volume["id"] == "vol2")
    total = sum(lecture["stats"]["total"] for lecture in volume["lectures"])
    print(f"第 2 期全部 {len(volume['lectures'])} 讲、{total} 题通过复核。")
