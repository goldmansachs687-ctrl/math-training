"""核查第 2 期首批三讲的原书清点、数据、同模型和发布资源。"""

import json
import re
from pathlib import Path

from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
ORIGINS = {"讲义原题", "练习册原题", "AI变式补充", "拓展专项练", "二试附加挑战"}
BOOK_ORIGINS = {"handout": "讲义原题", "workbook": "练习册原题"}
# 物理首尾页、题卡数及按小问拆开后的题数来自独立翻页清点。
SOURCE_COUNTS = {
    "lec01": {"handout": (6, 19, 14, 47), "workbook": (3, 13, 20, 42)},
    "lec02": {"handout": (20, 29, 15, 23), "workbook": (14, 18, 10, 15)},
    "lec03": {"handout": (30, 39, 15, 20), "workbook": (19, 23, 11, 11)},
}
MATH_SPAN = re.compile(r"\$\$[\s\S]+?\$\$|\$(?!\$)[^$]+?\$|\\\[[\s\S]+?\\\]|\\\([\s\S]+?\\\)")
MATH_EDGE = re.compile(r"\$|\\[\[\]()]")
SUBPART = re.compile(r"（([1-9]\d*)）")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def walk_strings(value, location=""):
    if isinstance(value, str):
        yield location, value
    elif isinstance(value, dict):
        for key, child in value.items():
            yield from walk_strings(child, f"{location}.{key}")
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from walk_strings(child, f"{location}[{index}]")


def subparts(text):
    return list(dict.fromkeys(SUBPART.findall(MATH_SPAN.sub("", text))))


def check_sources(lecture, data, questions, crops, source_counts=SOURCE_COUNTS):
    books = data["source_inventory"]["books"]
    for book, (first, last, count, part_count) in source_counts[lecture].items():
        record = books[book]
        rows = record["pages"]
        require((record["first_page"], record["last_page"]) == (first, last) and
                [row["page"] for row in rows] == list(range(first, last + 1)),
                f"{lecture} {book} 原书页码不连续或边界错误")
        ids = {q["id"] for q in questions.values() if q["origin_tag"] == BOOK_ORIGINS[book]}
        require(len(ids) == count, f"{lecture} {book} 原题为 {len(ids)}/{count} 题")
        actual_parts = sum(max(1, len(subparts(questions[qid]["stem"]))) for qid in ids)
        require(actual_parts == part_count, f"{lecture} {book} 拆问后为 {actual_parts}/{part_count} 题")
        for qid in ids:
            image = Path(questions[qid]["image_path"])
            regions = crops.get(image.stem, [])
            pages = {row["page"] for row in rows if qid in row["question_ids"]}
            require(regions and all(region[0] == book and region[1] in pages for region in regions),
                    f"{lecture}/{qid} 裁图与原书台账不符")


def check_questions(lecture, data, questions):
    groups = [set(group["question_ids"]) for group in data["method_summary"]]
    covered = set().union(*groups)
    require(covered == set(questions), f"{lecture} 方法总结漏题或含未知题号")
    require({q["origin_tag"] for q in questions.values()} == ORIGINS, f"{lecture} 缺少题目来源")
    mismatched = []
    for qid, question in questions.items():
        related = question["related_ids"]
        require(related and related[0] in questions and related[0] != qid,
                f"{lecture}/{qid} 缺有效同模型首题")
        target_id = related[0]
        tag_overlap = set(question["model_tags"]).intersection(questions[target_id]["model_tags"])
        if not tag_overlap and not any({qid, target_id} <= group for group in groups):
            mismatched.append(f"{qid}→{target_id}")
        indices = subparts(question["stem"])
        if len(indices) > 1:
            for field in ("answer", "level3_solution"):
                require(subparts(question[field]) == indices,
                        f"{lecture}/{qid} 的 {field} 小问序号与题干不一致：{indices}")
    require(not mismatched, f"{lecture} 同模型首题不重合：{', '.join(mismatched)}")


def check_content(lecture, data, crops):
    images = set()
    question_images = {
        DOCS / question["image_path"][2:]
        for question in data["questions"]
        if question["origin_tag"] in BOOK_ORIGINS.values()
    }
    math_spans = 0
    for location, value in walk_strings(data):
        spans = MATH_SPAN.findall(value)
        require(not MATH_EDGE.search(MATH_SPAN.sub("", value)), f"{lecture}{location} 的数学定界符未配对")
        for span in spans:
            if not span.startswith(("$$", r"\[")):
                require(all(ord(char) >= 32 for char in span),
                        f"{lecture}{location} 的行内公式含控制字符，检查 LaTeX 转义")
        math_spans += len(spans)
        if value.startswith("./assets/images/"):
            require(value.startswith(f"./assets/images/vol2/{lecture}/"), f"{lecture}{location} 图片位置错误")
            images.add(DOCS / value[2:])
    for image in images:
        require(image.is_file() and 0 < image.stat().st_size <= 150_000, f"图片缺失或超限：{image.name}")
        if image.suffix != ".svg":
            with Image.open(image) as picture:
                picture.load()
                if image in question_images:
                    darkest, lightest = picture.convert("L").getextrema()
                    require(lightest - darkest >= 16, f"原题裁图疑似空白：{lecture}/{image.name}")
    require({image.stem for image in images if image.suffix == ".webp"} == set(crops),
            f"{lecture} 的裁图坐标与题库图片引用不一致")
    return len(images), max(image.stat().st_size for image in images), math_spans


def check_payload(path, expected):
    require(read_json(path) == expected, f"发布 JSON 未同步：{path.name}")
    prefix = "document.currentScript.mathTrainingData = JSON.parse("
    suffix = ");\n"
    js_path = path.with_suffix(".local.js")
    payload = js_path.read_text(encoding="utf-8")
    require(payload.startswith(prefix) and payload.endswith(suffix), f"发布脚本格式错误：{js_path.name}")
    packed = json.loads(payload[len(prefix):-len(suffix)])
    require(json.loads(packed) == expected, f"发布脚本未同步：{js_path.name}")


def main(source_counts=SOURCE_COUNTS):
    manifest = read_json(ROOT / "data" / "manifest.json")
    published = read_json(DOCS / "data" / "manifest.json")
    volume = next(volume for volume in manifest["volumes"] if volume["id"] == "vol2")
    published_volume = next(volume for volume in published["volumes"] if volume["id"] == "vol2")
    expected_ids = [f"lec{number:02d}" for number in range(1, 16)]
    require([row["id"] for row in volume["lectures"]] == expected_ids, "第 2 期目录不全或讲次顺序错误")
    require(volume["chapter_start"] == published_volume["chapter_start"] == 4, "第 2 期原书章号须从第四章起")
    ready = {row["id"] for row in volume["lectures"] if row["status"] == "ready"}
    require(set(source_counts) <= ready, "第 2 期待验收的讲次尚未全部开放")
    check_payload(DOCS / "data" / "manifest.json", published)
    for entry, published_entry in zip(volume["lectures"], published_volume["lectures"], strict=True):
        lecture = entry["id"]
        require({key: value for key, value in published_entry.items() if key != "stats"} == entry,
                f"{lecture} 发布目录不一致")
        if lecture not in source_counts:
            continue
        data = read_json(ROOT / "data" / "vol2" / f"{lecture}.json")
        crops = read_json(ROOT / "pipeline" / f"crops_vol2_{lecture}.json")
        questions = {q["id"]: q for q in data["questions"]}
        check_sources(lecture, data, questions, crops, source_counts)
        check_questions(lecture, data, questions)
        image_count, max_size, span_count = check_content(lecture, data, crops)
        check_payload(DOCS / "data" / "vol2" / f"{lecture}.json", data)
        require(published_entry["stats"]["total"] == len(questions), f"{lecture} 发布题量不符")
        print(f"{lecture}：原书清点通过；方法覆盖 {len(questions)}/{len(questions)}；同模型零重合 0；"
              f"数学公式 {span_count} 处配对；图片 {image_count} 张，最大 {max_size:,} 字节；发布副本一致。")


if __name__ == "__main__":
    main()
