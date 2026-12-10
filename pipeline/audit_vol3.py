"""检验第 3 期题库结构、原图与站点发布副本。"""

import re
from collections import Counter

from audit_vol2_lec01_03 import (
    BOOK_ORIGINS, DOCS, ROOT, check_content, check_payload, check_questions,
    read_json, require, subparts, walk_strings,
)
from crop_vol3 import PAGE_RANGES

# 两册逐页清点得到的（原题卡数，按编号拆分后的问数）。
# 第 1 讲讲义计入知识导航的辨析例；第 6 讲练习册的同一原题内两项要求均计入。
SOURCE_COUNTS = {
    "lec01": {"handout": (16, 34), "workbook": (33, 65)},
    "lec02": {"handout": (15, 29), "workbook": (26, 54)},
    "lec03": {"handout": (12, 23), "workbook": (16, 21)},
    "lec04": {"handout": (11, 14), "workbook": (9, 11)},
    "lec05": {"handout": (16, 24), "workbook": (15, 15)},
    "lec06": {"handout": (15, 21), "workbook": (15, 26)},
    "lec07": {"handout": (12, 13), "workbook": (13, 14)},
}

REQUIRED_FIELDS = {
    "id", "title", "stem", "origin_tag", "tier", "model_tags", "level1_hint",
    "level2_hint", "level3_solution", "answer", "related_ids", "source_ref", "image_path",
}


def validate_questions(data):
    lecture = data["id"]
    questions = {q["id"]: q for q in data["questions"]}
    require(len(questions) == len(data["questions"]), f"{lecture} 的题号重复")
    check_questions(lecture, data, questions)
    require({qid for qid, row in questions.items() if row["tier"] == "L4"} == {"c01", "c02"},
            f"{lecture} 的二试附加挑战应为 c01 和 c02")
    for qid, row in questions.items():
        missing = REQUIRED_FIELDS - row.keys()
        require(not missing, f"{lecture}/{qid} 缺少字段 {sorted(missing)}")
        for field in ("answer", "level3_solution"):
            require(not row[field].rstrip().endswith(("；", ";")), f"{lecture}/{qid} {field} 结尾残留分号")
        if row["tier"] in {"L2", "L3", "L4"}:
            visible = re.sub(r"\\[A-Za-z]+", "", row["level3_solution"])
            require(sum(character.isalnum() for character in visible) >= 45,
                    f"{lecture}/{qid} 的分步解析少于 45 字")
    for location, value in walk_strings(data):
        require(value.count("$") % 2 == 0, f"{lecture}{location} 的 LaTeX 美元标记未配对")


def check_sources(lecture, data, crops):
    inventory = data["source_inventory"]
    books = inventory["books"]
    for book, (first, last) in PAGE_RANGES[lecture].items():
        record = books[book]
        rows = record["pages"]
        require((record["first_page"], record["last_page"]) == (first, last)
                and [row["page"] for row in rows] == list(range(first, last+1)),
                f"{lecture}/{book} 的原书页码缺失或越界")
        originals = [q for q in data["questions"] if q["origin_tag"] == BOOK_ORIGINS[book]]
        parts = sum(max(1, len(subparts(q["stem"]))) for q in originals)
        require((len(originals), parts) == SOURCE_COUNTS[lecture][book],
                f"{lecture}/{book} 原题卡数或小问数与原书清点不同")
        for q in originals:
            pages = {row["page"] for row in rows if q["id"] in row["question_ids"]}
            sizes = crops.get(q["image_path"].rsplit("/", 1)[-1].removesuffix(".webp"), [])
            require(sizes and all(region[0] == book for region in sizes) and {region[1] for region in sizes} == pages,
                    f"{lecture}/{q['id']} 的裁图与页台账不一致")


def main():
    source = read_json(ROOT / "data" / "manifest.json")
    published = read_json(DOCS / "data" / "manifest.json")
    source_volume = next(v for v in source["volumes"] if v["id"] == "vol3")
    volume = next(v for v in published["volumes"] if v["id"] == "vol3")
    require(volume["title"] == source_volume["title"] == "第 3 期", "第 3 期期名不符")
    require(volume["chapter_start"] == source_volume["chapter_start"] == 8, "第 3 期应从第八章开始")
    require([e["id"] for e in volume["lectures"]] == list(PAGE_RANGES), "第 3 期目录讲次有缺项")
    check_payload(DOCS / "data" / "manifest.json", published)

    count = Counter()
    for entry, published_entry in zip(source_volume["lectures"], volume["lectures"], strict=True):
        lecture = entry["id"]
        require(entry == {key: value for key, value in published_entry.items() if key != "stats"},
                f"{lecture} 的发布目录与原稿不一致")
        if entry["status"] != "ready":
            continue
        relative = f"vol3/{lecture}.json"
        data = read_json(ROOT / "data" / relative)
        crops = read_json(ROOT / "pipeline" / f"crops_vol3_{lecture}.json")
        validate_questions(data)
        check_sources(lecture, data, crops)
        images, largest, formulas = check_content(lecture, data, crops, "vol3")
        check_payload(DOCS / "data" / relative, data)
        num_questions = len(data["questions"])
        require(published_entry["stats"]["total"] == num_questions, f"{lecture} 发布题数不符")
        originals = sum(q["origin_tag"] in BOOK_ORIGINS.values() for q in data["questions"])
        parts = sum(max(1, len(subparts(q["stem"]))) for q in data["questions"]
                    if q["origin_tag"] in BOOK_ORIGINS.values())
        print(f"{lecture}：{num_questions} 题，其中原题 {originals} 题、按编号共 {parts} 问；"
              f"方法覆盖 {num_questions}/{num_questions}；同模型零重合 0；"
              f"图片 {images} 张，最大 {largest:,} 字节；公式 {formulas} 处；发布副本一致。")
        count.update(lectures=1, questions=num_questions, images=images, formulas=formulas)
    print(f"第 3 期已上线 {count['lectures']}/{len(PAGE_RANGES)} 讲、{count['questions']} 题；"
          f"图片 {count['images']} 张；公式 {count['formulas']} 处。")


if __name__ == "__main__":
    main()
