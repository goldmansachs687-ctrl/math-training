"""用各讲单独编写的独立算式核验刊出的题干、步骤及答案。"""
import json
from pathlib import Path

from check_handout import verify as check_handout
from check_workbook import verify as check_workbook
from check_vol1_lec02 import verify as second_lecture
from check_vol1_lec03 import verify as third_lecture
from check_vol1_lec04 import verify as fourth_lecture
from check_vol1_lec05 import verify as fifth_lecture
from check_vol1_lectures06_08 import verify_06, verify_07, verify_08
from check_vol1_lec09 import verify as ninth_lecture
from check_vol1_lec10 import verify as tenth_lecture
from check_vol1_lec11 import verify as eleventh_lecture
from check_vol1_lec12_14 import verify_vol1_lec12, verify_vol1_lec13, verify_vol1_lec14
from check_vol1_lec15 import verify as fifteenth_lecture
from check_vol2_lec01_03 import verify_vol2_lec01, verify_vol2_lec02, verify_vol2_lec03
from check_vol2_lec04_06 import verify_vol2_lec04, verify_vol2_lec05, verify_vol2_lec06
from check_vol2_lec07_09 import verify_vol2_lec07, verify_vol2_lec08, verify_vol2_lec09
from check_vol2_lec10_11 import verify_lec10 as verify_vol2_lec10, verify_lec11 as verify_vol2_lec11
from check_vol2_lec12_13 import verify_vol2_lec12, verify_vol2_lec13
from check_vol2_lec14 import verify as verify_vol2_lec14
from check_vol2_lec15 import verify as verify_vol2_lec15
from check_vol3_lec01_02 import verify_lec01 as verify_vol3_lec01, verify_lec02 as verify_vol3_lec02
from check_vol3_lec03_04 import verify_lec03 as verify_vol3_lec03, verify_lec04 as verify_vol3_lec04
from check_vol3_lec05_06 import verify_lec05 as verify_vol3_lec05, verify_lec06 as verify_vol3_lec06
from check_vol3_lec07 import verify_lec07 as verify_vol3_lec07
from check_vol4a_lec01_02 import verify_lec01 as verify_vol4a_lec01, verify_lec02 as verify_vol4a_lec02
from check_vol4a_lec03_04 import verify_lec03 as verify_vol4a_lec03, verify_lec04 as verify_vol4a_lec04
from check_vol4a_lec05_06 import verify_lec05 as verify_vol4a_lec05, verify_lec06 as verify_vol4a_lec06
from check_vol4a_lec07 import verify_lec07 as verify_vol4a_lec07
from check_vol4b_lec01_02 import verify_lec01 as verify_vol4b_lec01, verify_lec02 as verify_vol4b_lec02
from check_vol4b_lec03_04 import verify_lec03 as verify_vol4b_lec03, verify_lec04 as verify_vol4b_lec04
from check_vol4b_lec05_06 import verify_lec05 as verify_vol4b_lec05, verify_lec06 as verify_vol4b_lec06
from check_vol4b_lec07_08 import verify_lec07 as verify_vol4b_lec07, verify_lec08 as verify_vol4b_lec08
from check_vol5_lec01 import verify_lec01 as verify_vol5_lec01
from check_vol5_lec02_03 import verify_lec02 as verify_vol5_lec02, verify_lec03 as verify_vol5_lec03
from check_vol5_lec04 import verify_lec04 as verify_vol5_lec04
from check_vol5_lec05 import verify_lec05 as verify_vol5_lec05
from check_vol5_lec06 import verify_lec06 as verify_vol5_lec06
from check_vol5_lec07_08 import verify_lec07 as verify_vol5_lec07, verify_lec08 as verify_vol5_lec08
from check_vol5_lec09 import verify_lec09 as verify_vol5_lec09
from check_vol5_lec10 import verify_lec10 as verify_vol5_lec10
from check_vol5_lec11 import verify_lec11 as verify_vol5_lec11
from check_vol5_lec12 import verify_lec12 as verify_vol5_lec12
from check_vol5_lec13 import verify_lec13 as verify_vol5_lec13
from check_vol5_lec14 import verify_lec14 as verify_vol5_lec14
from check_vol5_lec15 import verify_lec15 as verify_vol5_lec15
from check_vol6a_lec01 import verify_lec01 as verify_vol6a_lec01
from check_vol6a_lec02 import verify_lec02 as verify_vol6a_lec02
from check_vol6a_lec03 import verify_lec03 as verify_vol6a_lec03
from check_vol6a_lec04 import verify_lec04 as verify_vol6a_lec04
from check_vol6a_lec05 import verify_lec05 as verify_vol6a_lec05
from check_vol6a_lec06 import verify_lec06 as verify_vol6a_lec06
from check_vol6a_lec07 import verify_lec07 as verify_vol6a_lec07
from check_original import verify as check_original, verify_extensions

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def first_lecture(data):
    expected = ({f"h{i:02}" for i in range(1, 16)} |
                {f"w{i:02}" for i in range(1, 26)} |
                {f"v{i:02}" for i in range(1, 12)} |
                {f"c{i:02}" for i in range(1, 6)} |
                {f"e{i}{j}" for i in range(1, 4) for j in range(1, 4)})
    questions = data["questions"]
    if {q["id"] for q in questions} != expected or len(questions) != len(expected):
        raise ValueError("第 1 讲应含 15 道讲义、25 张练习册题卡、11 道变式、9 道专项练及 5 道二试附加题")
    expected_origins = {"h": "讲义原题", "w": "练习册原题", "v": "AI变式补充", "e": "拓展专项练", "c": "二试附加挑战"}
    if any(q["origin_tag"] != expected_origins[q["id"][0]] for q in questions):
        raise ValueError("第 1 讲中有题目的来源标签与题号不一致")
    if [e["id"] for e in data["extensions"]] != ["ext01", "ext02", "ext03"] or len(data["handout_summary"]) < 3:
        raise ValueError("第 1 讲缺少规定的知识卡片或拓展点")
    checks = {"h": check_handout, "w": check_workbook, "e": check_original, "v": check_original, "c": check_original}
    for q in questions:
        try:
            result = checks[q["id"][0]](q)
            if result is False:
                raise ValueError("验算返回失败")
        except Exception as exc:
            raise ValueError(f'{q["id"]} {q["title"]} 验算失败：{exc!r}') from exc
        print(f'  PASS  {q["id"]}  {q["title"]}')

    verify_extensions(data["extensions"])
    print("  PASS  ext01–ext03 拓展示例与推导")


# 每次上线新讲，必须在这里登记该讲的逐题验算函数。
LECTURE_CHECKS = {
    ("vol1", "lec01"): first_lecture,
    ("vol1", "lec02"): second_lecture,
    ("vol1", "lec03"): third_lecture,
    ("vol1", "lec04"): fourth_lecture,
    ("vol1", "lec05"): fifth_lecture,
    ("vol1", "lec06"): verify_06,
    ("vol1", "lec07"): verify_07,
    ("vol1", "lec08"): verify_08,
    ("vol1", "lec09"): ninth_lecture,
    ("vol1", "lec10"): tenth_lecture,
    ("vol1", "lec11"): eleventh_lecture,
    ("vol1", "lec12"): verify_vol1_lec12,
    ("vol1", "lec13"): verify_vol1_lec13,
    ("vol1", "lec14"): verify_vol1_lec14,
    ("vol1", "lec15"): fifteenth_lecture,
    ("vol2", "lec01"): verify_vol2_lec01,
    ("vol2", "lec02"): verify_vol2_lec02,
    ("vol2", "lec03"): verify_vol2_lec03,
    ("vol2", "lec04"): verify_vol2_lec04,
    ("vol2", "lec05"): verify_vol2_lec05,
    ("vol2", "lec06"): verify_vol2_lec06,
    ("vol2", "lec07"): verify_vol2_lec07,
    ("vol2", "lec08"): verify_vol2_lec08,
    ("vol2", "lec09"): verify_vol2_lec09,
    ("vol2", "lec10"): verify_vol2_lec10,
    ("vol2", "lec11"): verify_vol2_lec11,
    ("vol2", "lec12"): verify_vol2_lec12,
    ("vol2", "lec13"): verify_vol2_lec13,
    ("vol2", "lec14"): verify_vol2_lec14,
    ("vol2", "lec15"): verify_vol2_lec15,
    ("vol3", "lec01"): verify_vol3_lec01,
    ("vol3", "lec02"): verify_vol3_lec02,
    ("vol3", "lec03"): verify_vol3_lec03,
    ("vol3", "lec04"): verify_vol3_lec04,
    ("vol3", "lec05"): verify_vol3_lec05,
    ("vol3", "lec06"): verify_vol3_lec06,
    ("vol3", "lec07"): verify_vol3_lec07,
    ("vol4a", "lec01"): verify_vol4a_lec01,
    ("vol4a", "lec02"): verify_vol4a_lec02,
    ("vol4a", "lec03"): verify_vol4a_lec03,
    ("vol4a", "lec04"): verify_vol4a_lec04,
    ("vol4a", "lec05"): verify_vol4a_lec05,
    ("vol4a", "lec06"): verify_vol4a_lec06,
    ("vol4a", "lec07"): verify_vol4a_lec07,
    ("vol4b", "lec01"): verify_vol4b_lec01,
    ("vol4b", "lec02"): verify_vol4b_lec02,
    ("vol4b", "lec03"): verify_vol4b_lec03,
    ("vol4b", "lec04"): verify_vol4b_lec04,
    ("vol4b", "lec05"): verify_vol4b_lec05,
    ("vol4b", "lec06"): verify_vol4b_lec06,
    ("vol4b", "lec07"): verify_vol4b_lec07,
    ("vol4b", "lec08"): verify_vol4b_lec08,
    ("vol5", "lec01"): verify_vol5_lec01,
    ("vol5", "lec02"): verify_vol5_lec02,
    ("vol5", "lec03"): verify_vol5_lec03,
    ("vol5", "lec04"): verify_vol5_lec04,
    ("vol5", "lec05"): verify_vol5_lec05,
    ("vol5", "lec06"): verify_vol5_lec06,
    ("vol5", "lec07"): verify_vol5_lec07,
    ("vol5", "lec08"): verify_vol5_lec08,
    ("vol5", "lec09"): verify_vol5_lec09,
    ("vol5", "lec10"): verify_vol5_lec10,
    ("vol5", "lec11"): verify_vol5_lec11,
    ("vol5", "lec12"): verify_vol5_lec12,
    ("vol5", "lec13"): verify_vol5_lec13,
    ("vol5", "lec14"): verify_vol5_lec14,
    ("vol5", "lec15"): verify_vol5_lec15,
    ("vol6a", "lec01"): verify_vol6a_lec01,
    ("vol6a", "lec02"): verify_vol6a_lec02,
    ("vol6a", "lec03"): verify_vol6a_lec03,
    ("vol6a", "lec04"): verify_vol6a_lec04,
    ("vol6a", "lec05"): verify_vol6a_lec05,
    ("vol6a", "lec06"): verify_vol6a_lec06,
    ("vol6a", "lec07"): verify_vol6a_lec07,
}


def verify(volume_id, lecture_id, data):
    if not __debug__:
        raise RuntimeError("请使用普通 Python 模式运行，以启用数学断言。")
    key = (volume_id, lecture_id)
    if key not in LECTURE_CHECKS:
        raise ValueError(f"{volume_id}/{lecture_id} 尚未登记数学验算")
    if volume_id == "vol3":
        from audit_vol3 import validate_questions
        validate_questions(data)
    elif volume_id in {"vol4a", "vol4b", "vol5", "vol6a"}:
        from audit_volume import validate_questions, validate_sources
        validate_questions(data)
        validate_sources(volume_id, lecture_id, data)
    LECTURE_CHECKS[key](data)
    return len(data["questions"])


def main():
    total = 0
    for volume in read_json(SOURCE / "manifest.json")["volumes"]:
        for lecture in volume["lectures"]:
            if lecture["status"] == "ready":
                data = read_json(SOURCE / volume["id"] / (lecture["id"] + ".json"))
                total += verify(volume["id"], lecture["id"], data)
    print(f"数学验算通过，共 {total} 题。")


if __name__ == "__main__":
    main()
