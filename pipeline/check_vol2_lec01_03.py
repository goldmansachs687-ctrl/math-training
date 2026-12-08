"""第 2 期首批三讲的独立数学验算入口。"""

import json
from pathlib import Path

from check_vol2_lec01 import verify as verify_vol2_lec01
from check_vol2_lec02 import verify_vol2_lec02
from check_vol2_lec03 import verify as verify_vol2_lec03


def main():
    source = Path(__file__).resolve().parents[1] / "data" / "vol2"
    checks = {
        "lec01": verify_vol2_lec01,
        "lec02": verify_vol2_lec02,
        "lec03": verify_vol2_lec03,
    }
    if not __debug__:
        raise RuntimeError("请使用普通 Python 模式运行，以启用数学断言。")
    for lecture, verify in checks.items():
        with (source / f"{lecture}.json").open(encoding="utf-8") as file:
            verify(json.load(file))


if __name__ == "__main__":
    main()
