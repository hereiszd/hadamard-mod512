"""Build or check the December 17–18 index from the published Gram receipts."""
import argparse
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
INDEX = ROOT / "CERTIFICATES.md"
NOTES = {
    "17-cyclotomic": [5308, 9004, 11548, 21292],
    "17-380": [3452, 9596, 11756, 20684],
    "18-5948": [5948],
    "18-six": [6652, 11068],
    "18-388": [11652, 17796, 19956],
    "18-468": [10708, 12756],
    "18-252": [4348],
    "18-204": [8396],
    "18-316": [15164],
    "18-legendre": [15796, 8684, 23036],
    "18-17396-29692": [17396, 29692],
    "18-7484": [7484],
    "18-436": [13236],
    "18-all64": [5276, 6476, 7148, 8108, 10748, 13228, 26612],
}


def build():
    notes = {n: title for title, orders in NOTES.items() for n in orders}
    paths = [*RESULTS.glob("*_verified_2026121[78].json"),
             RESULTS / "extend_9004_21292_20261217.json",
             RESULTS / "extend_2876_15164_20261218.json"]
    rows = {}
    for path in paths:
        data = json.loads(path.read_bytes())["full_matrix"]
        n = data["order"]
        assert n not in rows and n % 8 == 4
        count = n * (n - 1) // 2
        gcds = []
        for side in ("rows", "columns"):
            part = data[side]
            hist = part["off_diagonal"]
            assert part["diagonal"] == n and part["mod512"] is True
            assert part["bad_pairs_mod512"] == 0
            assert sum(c for _, c in hist) == part["pairs_checked"] == count
            assert all(c > 0 and v % 512 == 0 for v, c in hist)
            assert re.fullmatch("[0-9a-f]{64}", data["sha256_packed_" + side])
            g = math.gcd(*(v for v, _ in hist))
            assert g == part["gcd"]
            gcds.append(g)
        note = notes.get(n)
        if not note:
            assert path.name.startswith("multigroup_")
            note = "18-multigroup"
        article = ROOT / "updates" / f"2026-12-{note}.md"
        assert article.is_file()
        rows[n] = (f"| [{n}](results/{path.name}) | {n % 512} | {count:,} | "
                   f"{gcds[0]} | {gcds[1]} | [推导](updates/{article.name}) |")
    assert len(rows) == 48 and notes.keys() <= rows.keys()
    intro = """# 48 阶双侧模 512 证书

[项目首页](README.md) · [复算指南](REPRODUCING.md) · [全阶证明](updates/2026-12-18-all64.md)

点击阶数查看原始回执。每份回执在 full_matrix 下分别记录行、列的位串散列和内积分布。表中每侧的对数均为 $n(n-1)/2$，最大公因数取自该侧全部非对角内积。两列均为 512 的倍数，且对角内积均为 $n$。

这些是 2026 年 12 月 17 至 18 日的显式模构造。有的用作递推起点，有的提供备用证书，不能把 48 加到有限基例总数上。5308 阶的普通矩阵与这里的模证书请见[双证书对照](updates/2026-12-18-5308.md)。

| 阶数与回执 | 模 512 余类 | 每侧向量对数 | 行内积 gcd | 列内积 gcd | 构造 |
| ---: | ---: | ---: | ---: | ---: | --- |
"""
    return intro + "\n".join(rows[n] for n in sorted(rows)) + "\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    text = build()
    if parser.parse_args().write:
        INDEX.write_text(text, encoding="utf8", newline="\n")
    elif INDEX.read_text(encoding="utf8") != text:
        raise SystemExit("Index differs from the receipts.")
    print("48 receipts checked on both sides.")
