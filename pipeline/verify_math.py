"""用各讲单独编写的独立算式核验刊出的题干、步骤及答案。"""
import json
from pathlib import Path

from check_handout import verify as check_handout
from check_workbook import verify as check_workbook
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
LECTURE_CHECKS = {("vol1", "lec01"): first_lecture}


def verify(volume_id, lecture_id, data):
    if not __debug__:
        raise RuntimeError("请使用普通 Python 模式运行，以启用数学断言。")
    key = (volume_id, lecture_id)
    if key not in LECTURE_CHECKS:
        raise ValueError(f"{volume_id}/{lecture_id} 尚未登记数学验算")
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
