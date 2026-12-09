"""第 2 期第 7–9 讲独立验算的批次入口。"""

import json
from pathlib import Path

from check_vol2_lec07 import verify as verify_vol2_lec07
from check_vol2_lec08 import verify as verify_vol2_lec08
from check_vol2_lec09 import verify as verify_vol2_lec09


def main():
    source = Path(__file__).resolve().parents[1] / "data" / "vol2"
    checks = {
        "lec07": verify_vol2_lec07,
        "lec08": verify_vol2_lec08,
        "lec09": verify_vol2_lec09,
    }
    if not __debug__:
        raise RuntimeError("请使用普通 Python 模式运行，以启用数学断言。")
    for lecture, verify in checks.items():
        with (source / f"{lecture}.json").open(encoding="utf-8") as file:
            verify(json.load(file))


if __name__ == "__main__":
    main()
