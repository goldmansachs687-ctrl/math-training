"""校验来源数据和数学，全部通过之后再同步网站数据。"""
import json
import os
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree

from PIL import Image

from verify_math import ROOT, SOURCE, read_json, verify

DOCS = ROOT / "docs"
TIERS = ("L1", "L2", "L3", "L4")
ORIGINS = ("讲义原题", "练习册原题", "AI变式补充", "拓展专项练", "二试附加挑战")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def identifier(value):
    return isinstance(value, str) and re.fullmatch(r"[a-z][a-z0-9_-]*", value)


def unique_ids(rows, label):
    require(isinstance(rows, list), f"{label} 应为列表")
    ids = [row["id"] for row in rows]
    require(all(identifier(i) for i in ids) and len(set(ids)) == len(ids), f"{label} 编号不合法或重复")
    return set(ids)


def nonempty(row, *keys):
    for k in keys:
        require(isinstance(row.get(k), str) and row[k].strip(), f'{row.get("id", "")} 缺少 {k}')


def check_picture(q, volume, lecture, image_sizes):
    image = q.get("image_path")
    if image:
        check_image_file(image, volume, lecture, image_sizes)
    else:
        require(q["origin_tag"] not in ORIGINS[:2], f'{q["id"]} 缺原题图')
    figures = q.get("answer_figures", [])
    require(isinstance(figures, list), f'{q["id"]} 解析图应为列表')
    for figure in figures:
        require(isinstance(figure, dict), f'{q["id"]} 解析图格式不合法')
        nonempty(figure, "image_path", "caption", "alt")
        check_image_file(figure["image_path"], volume, lecture, image_sizes)


def svg_size(path):
    attrs = ElementTree.parse(path).getroot().attrib
    lengths = [attrs.get(key, "").removesuffix("px") for key in ("width", "height")]
    if all(re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value) for value in lengths):
        return tuple(float(value) for value in lengths)
    if "viewBox" in attrs:
        _, _, width, height = map(float, attrs["viewBox"].replace(",", " ").split())
        return width, height
    return 300, 150


def check_image_file(image, volume, lecture, image_sizes):
    base = f"./assets/images/{volume}/{lecture}/"
    require(image.startswith(base) and re.fullmatch(r"[a-zA-Z0-9_-]+\.(webp|png|jpg|svg)", image[len(base):]),
            f"图片路径不合法：{image}")
    path = DOCS / image[2:]
    if path.name in image_sizes:
        return
    require(path.is_file() and 0 < path.stat().st_size <= 150_000, f"图片缺失或超过 150 KB：{path}")
    if path.suffix == ".svg":
        width, height = svg_size(path)
    else:
        with Image.open(path) as im:
            width, height = im.size
            im.verify()
    require(width > 0 and height > 0, f"图片尺寸不合法：{path}")
    image_sizes[path.name] = f"{max(1, round(width))}x{max(1, round(height))}"


def check_inventory(data, index):
    """对照从原书独立清点的题数与题号顺序，拒绝漏项、重录和来源串号。"""
    groups = data["source_inventory"]["question_groups"]
    require(isinstance(groups, list) and groups, "缺原书逐组清点表")
    seen = set()
    for group in groups:
        nonempty(group, "origin_tag", "section", "pages")
        ids = group["question_ids"]
        require(group["origin_tag"] in ORIGINS[:2], "原书清点表来源不合法")
        require(isinstance(ids, list) and type(group["count"]) is int and
                len(ids) == group["count"] > 0, f'{group["section"]} 与原书清点数不符')
        for qid in ids:
            require(qid in index and qid not in seen, f"清点表题号缺失或重复：{qid}")
            q = index[qid]
            require(q["origin_tag"] == group["origin_tag"], f"{qid} 原书来源不符")
            if group["origin_tag"] == "练习册原题":
                require(group.get("tier") in TIERS[:3] and q["tier"] == group["tier"],
                        f"{qid} 与练习册原题分层不符")
                if group["section"] == "基础练习":
                    require(q["tier"] == "L1", f"{qid} 基础练习应归 L1")
                if group["section"].startswith("思维拓展"):
                    require(q["tier"] == "L3", f"{qid} 思维拓展应归 L3")
            seen.add(qid)
    expected = {q["id"] for q in index.values() if q["origin_tag"] in ORIGINS[:2]}
    require(seen == expected, f"原书清点表与题库不一致：{sorted(seen ^ expected)}")


def check_page_inventory(data, index, volume, lecture, ext_ids, image_sizes):
    books = data["source_inventory"]["books"]
    require(set(books) == {"handout", "workbook"}, "逐页台账须分别记录讲义与练习册")
    groups = data["knowledge_guide"]
    unique_ids(groups, "知识导航板块")
    sections = []
    for group in groups:
        nonempty(group, "title")
        require(group["sections"], "知识导航板块缺少小节")
        sections.extend((group["book"], sec) for sec in group["sections"])
    articles = data["original_readings"]
    for article in articles:
        require(article["kind"] in ("map", "guide", "reading"), "原书栏目类型不合法")
        if "related_extension" in article:
            require(article["related_extension"] in ext_ids, "趣味阅读关联的拓展不存在")
            nonempty(article, "connection")
        sections.append((article["book"], article))
    unique_ids([s for _, s in sections] + groups, "原书内容")
    expected = defaultdict(set)
    for book, section in sections:
        require(book in books, "原文来源书册不合法")
        nonempty(section, "title")
        require(any("text" in block for block in section["blocks"]), f'{section["id"]} 缺少原文转录')
        for block in section["blocks"]:
            page = block["page"]
            book_record = books[book]
            require(type(page) is int and book_record["first_page"] <= page <= book_record["last_page"],
                    f'{section["id"]} 原文的页码越界')
            expected[book, page].add(section["id"])
            fields = [f for f in ("text", "note", "image_path") if f in block]
            require(len(fields) == 1, "原文、配图和编校说明须独立成块")
            nonempty(block, fields[0])
            if fields[0] == "image_path":
                nonempty(block, "caption")
                check_image_file(block["image_path"], volume, lecture, image_sizes)
    for book, record in books.items():
        pages = record["pages"]
        first, last = record["first_page"], record["last_page"]
        require(1 <= first <= last and [p["page"] for p in pages] == list(range(first, last + 1)),
                f"{book} 逐页清单有漏页、重页或页序错误")
        origin = {"handout": "讲义原题", "workbook": "练习册原题"}[book]
        book_ids = {qid for qid, q in index.items() if q["origin_tag"] == origin}
        seen = set()
        for row in pages:
            nonempty(row, "description")
            require(row["kinds"] and all(isinstance(k, str) and k.strip() for k in row["kinds"]), "缺少页面性质")
            require(set(row["question_ids"]) <= book_ids, "页面引用了其他书册或不存在的原题")
            seen.update(row["question_ids"])
            require(set(row["content_ids"]) == expected[book, row["page"]], "原文与逐页台账引用不一致")
            if set(row["kinds"]) & {"知识导航", "知识互联网", "趣味阅读"}:
                require(row["content_ids"], f'{book} 第 {row["page"]} 页缺少原文条目')
            if set(row["kinds"]) & {"例题", "习题", "基础练习", "思维拓展"}:
                require(row["question_ids"], f'{book} 第 {row["page"]} 页缺少原题')
            if "facsimile" in row:
                check_image_file(row["facsimile"], volume, lecture, image_sizes)
        require(seen == book_ids, f"{book} 有原题未登记在对应页面")
    print(f"原书内容：{len(groups)} 个知识板块、{len(sections) - len(articles)} 节、"
          f"{len(articles)} 个讲读条目；已核对 {sum(len(b['pages']) for b in books.values())} 页。")


def validate(data, volume, lecture):
    require(data["id"] == lecture["id"] and data["title"] == lecture["title"], "讲次信息与目录不符")
    summaries = data["handout_summary"]
    require(isinstance(summaries, list) and summaries, "缺知识卡片")
    for s in summaries:
        nonempty(s, "title", "content")
    questions = data["questions"]
    ids = unique_ids(questions, "题目")
    require(ids, "上线讲次缺题")
    if "method_summary" in data:
        methods = data["method_summary"]
        require(isinstance(methods, list) and methods, "方法总结应为非空列表")
        covered = set()
        for method in methods:
            nonempty(method, "title", "when", "content")
            references = method["question_ids"]
            require(isinstance(references, list) and references and
                    all(isinstance(qid, str) and qid in ids for qid in references) and
                    len(references) == len(set(references)), f'{method["title"]} 关联的题号无效或重复')
            covered.update(references)
        require(covered == ids, f"方法总结尚未关联这些题目：{', '.join(sorted(ids - covered))}")
    ext_ids = unique_ids(data["extensions"], "拓展点")
    index = {q["id"]: q for q in questions}
    image_sizes = {}
    check_inventory(data, index)
    check_page_inventory(data, index, volume, lecture["id"], ext_ids, image_sizes)
    assigned = []
    for q in questions:
        nonempty(q, "title", "stem", "level1_hint", "level2_hint", "level3_solution", "answer")
        tags = q["model_tags"]
        require(isinstance(tags, list) and tags and all(isinstance(t, str) and t.strip() for t in tags), "缺模型标签")
        require(q["tier"] in TIERS and q["origin_tag"] in ORIGINS, f'{q["id"]} 标签不合法')
        related = q["related_ids"]
        require(isinstance(related, list) and related and set(related) <= (ids - {q["id"]}),
                f'{q["id"]} 同模型关联缺失或题号不合法')
        for target in related:
            require(set(tags).intersection(index[target]["model_tags"]),
                    f'{q["id"]} 与关联题 {target} 没有共同模型标签')
        require((q["tier"] == "L4") == (q["origin_tag"] == "二试附加挑战"), "二试附加的来源和层级须一致")
        if q["tier"] == "L1":
            require(q["origin_tag"] in ORIGINS[:2], f'{q["id"]} 原版筑基只收原题')
        if q["origin_tag"] in ORIGINS[:2]:
            nonempty(q, "source_ref")
            require(q.get("image_path", "").endswith(".webp"), f'{q["id"]} 缺原题 WebP')
        if q["origin_tag"] == ORIGINS[3]:
            require(q.get("extension_id") in ext_ids, "专项练缺拓展归属")
        check_picture(q, volume, lecture["id"], image_sizes)
    for e in data["extensions"]:
        nonempty(e, "title", "motivation", "derivation", "example")
        practice = e["practice_ids"]
        require(len(practice) == 3 and set(practice) <= ids, "每个拓展须关联三道有效题")
        rows = [index[i] for i in practice]
        require([q["tier"] for q in rows] == ["L2", "L2", "L3"] and
                all(q["origin_tag"] == ORIGINS[3] and q.get("extension_id") == e["id"] for q in rows),
                "专项练难度或归属有误")
        assigned.extend(practice)
    require(sorted(assigned) == sorted(q["id"] for q in questions if q["origin_tag"] == ORIGINS[3]), "专项练归属重复或缺失")
    tiers = Counter(q["tier"] for q in questions)
    origins = Counter(q["origin_tag"] for q in questions)
    require(set(tiers) == set(TIERS), "上线讲次须覆盖四个层级")
    return dict(total=len(questions),
                regular_ids=[q["id"] for q in questions if q["tier"] != "L4"],
                optional_ids=[q["id"] for q in questions if q["tier"] == "L4"],
                tiers={k: tiers[k] for k in TIERS},
                origins={k: origins[k] for k in ORIGINS}, extensions=len(ext_ids),
                image_sizes=image_sizes)


def write_atomic(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as tmp:
        tmp.write(text)
    os.replace(tmp.name, path)


def write_payload(path, data):
    write_atomic(path, json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    packed = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    script = f"document.currentScript.mathTrainingData = JSON.parse({json.dumps(packed)});\n"
    write_atomic(path.with_suffix(".local.js"), script)


def main():
    manifest = read_json(SOURCE / "manifest.json")
    unique_ids(manifest["volumes"], "期数")
    payloads = {}
    for volume in manifest["volumes"]:
        chapter_start = volume.get("chapter_start", 1)
        require(type(chapter_start) is int and chapter_start > 0, "期数的起始章号须为正整数")
        nonempty(volume, "title")
        lectures = volume["lectures"]
        unique_ids(lectures, "讲次")
        seen_numbers = set()
        for lec in lectures:
            nonempty(lec, "chapter", "title")
            n = lec["number"]
            require(type(n) is int and n > 0 and n not in seen_numbers, "讲号不合法或重复")
            seen_numbers.add(n)
            require(lec["status"] in ("ready", "coming_soon"), "状态不合法")
            if lec["status"] == "coming_soon":
                require("data_path" not in lec, "待更新讲次不应发布题库")
                lec.pop("stats", None)
                continue
            rel = Path(volume["id"]) / (lec["id"] + ".json")
            require(lec["data_path"] == "./data/" + rel.as_posix(), "题库路径与编号不符")
            data = read_json(SOURCE / rel)
            lec["stats"] = validate(data, volume["id"], lec)
            verify(volume["id"], lec["id"], data)
            payloads[rel] = data
            stats = lec["stats"]
            print(f'{rel} 共 {stats["total"]} 题；分层 {stats["tiers"]}；来源 {stats["origins"]}')
    webps = list((DOCS / "assets" / "images").rglob("*.webp"))
    largest = max((p.stat().st_size for p in webps), default=0)
    require(largest <= 150_000, "发布目录含超过 150 KB 的 WebP")
    print(f"缺图 0；WebP 共 {len(webps)} 张，最大 {largest:,} 字节，上限 150,000 字节。")
    target = DOCS / "data"
    for rel, data in payloads.items():
        write_payload(target / rel, data)
    write_payload(target / "manifest.json", manifest)
    for old in target.glob("*/*.json"):
        if old.relative_to(target) not in payloads:
            old.unlink()
    local_payloads = {rel.with_suffix(".local.js") for rel in payloads}
    for old in target.glob("*/*.local.js"):
        if old.relative_to(target) not in local_payloads:
            old.unlink()
    print(f"构建通过，已同步 {len(payloads)} 个讲次数据包。")


if __name__ == "__main__":
    main()
