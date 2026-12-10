"""复核新增卷册的原书清点、题库结构、图像与发布文件。"""

import argparse
from collections import Counter

from audit_vol2_lec01_03 import BOOK_ORIGINS, DOCS, ROOT, check_content, check_payload, read_json, require, subparts
from audit_vol3 import validate_questions
from crop_volume import read_spec


def validate_sources(volume, lecture, data):
    spec = read_spec(volume)["lectures"][lecture]
    crops = read_json(ROOT / "pipeline" / f"crops_{volume}_{lecture}.json")
    books = data["source_inventory"]["books"]

    for book, origin in BOOK_ORIGINS.items():
        first, last = spec["pages"][book]
        rows = books[book]["pages"]
        require((books[book]["first_page"], books[book]["last_page"]) == (first, last)
                and [row["page"] for row in rows] == list(range(first, last + 1)),
                f"{volume}/{lecture}/{book} 的原书页码缺失或越界")
        originals = [row for row in data["questions"] if row["origin_tag"] == origin]
        parts = sum(max(1, len(subparts(row["stem"]))) for row in originals)
        require([len(originals), parts] == spec["counts"][book],
                f"{volume}/{lecture}/{book} 的原题或小问数量与翻页清点不同")
        for question in originals:
            slug = question["image_path"].rsplit("/", 1)[-1].removesuffix(".webp")
            regions = crops.get(slug, [])
            pages = {row["page"] for row in rows if question["id"] in row["question_ids"]}
            require(regions and all(region[0] == book for region in regions)
                    and {region[1] for region in regions} == pages,
                    f"{volume}/{lecture}/{question['id']} 的裁图与页台账不一致")
    return crops


def audit(volume_id):
    spec = read_spec(volume_id)
    source = read_json(ROOT / "data" / "manifest.json")
    released = read_json(DOCS / "data" / "manifest.json")
    check_payload(DOCS / "data" / "manifest.json", released)
    source_volume = next(volume for volume in source["volumes"] if volume["id"] == volume_id)
    released_volume = next(volume for volume in released["volumes"] if volume["id"] == volume_id)

    for key in ("title", "chapter_start"):
        require(source_volume[key] == spec[key] == released_volume[key], f"{volume_id} 的 {key} 与原书目录不同")
    require([entry["id"] for entry in source_volume["lectures"]] == list(spec["lectures"]),
            f"{volume_id} 的讲次目录有漏项或顺序错位")
    for book, coverage in spec.get("page_coverage", {}).items():
        first, last = coverage
        pages = [page for lec in spec["lectures"].values()
                 for page in range(lec["pages"][book][0], lec["pages"][book][1] + 1)]
        require(pages == list(range(first, last + 1)), f"{volume_id}/{book} 的内容页有遗漏或重叠")

    count = Counter()
    for entry, published in zip(source_volume["lectures"], released_volume["lectures"], strict=True):
        lecture = entry["id"]
        require(entry == {key: value for key, value in published.items() if key != "stats"},
                f"{volume_id}/{lecture} 的发布目录与原稿不同")
        for key in ("title", "chapter"):
            require(entry[key] == spec["lectures"][lecture][key], f"{volume_id}/{lecture} 的 {key} 与原书不同")
        if entry["status"] != "ready":
            continue
        relative = f"{volume_id}/{lecture}.json"
        require(entry["data_path"] == "./data/" + relative, f"{volume_id}/{lecture} 的题库路径错误")
        data = read_json(ROOT / "data" / relative)
        validate_questions(data)
        crops = validate_sources(volume_id, lecture, data)
        images, largest, formulas = check_content(lecture, data, crops, volume_id)
        check_payload(DOCS / "data" / relative, data)
        questions = len(data["questions"])
        require(published["stats"]["total"] == questions, f"{volume_id}/{lecture} 发布题量错误")
        source_counts = spec["lectures"][lecture]["counts"].values()
        originals, parts = (sum(items) for items in zip(*source_counts, strict=True))
        print(f"{volume_id}/{lecture}：{questions} 题，原题 {originals} 题共 {parts} 问；"
              f"方法覆盖 {questions}/{questions}，同模型零重合 0；"
              f"图片 {images} 张，最大 {largest:,} 字节；公式 {formulas} 处；发布副本一致。")
        count.update(lectures=1, questions=questions, images=images)
    print(f"{spec['title']}开放 {count['lectures']}/{len(spec['lectures'])} 讲、"
          f"{count['questions']} 题、{count['images']} 张图。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("volumes", nargs="+", help="需要审计的卷册编号")
    for volume in parser.parse_args().volumes:
        audit(volume)
