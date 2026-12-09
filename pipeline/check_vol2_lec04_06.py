"""第 2 期第 4–6 讲独立验算的批次入口。"""

import json
from pathlib import Path

from check_vol2_lec04 import verify as verify_vol2_lec04
from check_vol2_lec05 import verify as verify_vol2_lec05
from check_vol2_lec06 import verify as verify_vol2_lec06


def main():
    source = Path(__file__).resolve().parents[1] / "data" / "vol2"
    checks = {
        "lec04": verify_vol2_lec04,
        "lec05": verify_vol2_lec05,
        "lec06": verify_vol2_lec06,
    }
    if not __debug__:
        raise RuntimeError("请使用普通 Python 模式运行，以启用数学断言。")
    for lecture, verify in checks.items():
        with (source / f"{lecture}.json").open(encoding="utf-8") as file:
            verify(json.load(file))


if __name__ == "__main__":
    main()
