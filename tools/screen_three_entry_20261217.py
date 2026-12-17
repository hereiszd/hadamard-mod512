"""Screen only the direct orders in arXiv:2612.25699v1, Theorem 1.3."""
import csv
import json
from pathlib import Path

from reduction import prime_power

ROOT = Path(__file__).resolve().parents[1]


def screen(gaps):
    a, b = [], []
    for n in gaps:
        # The 8q lift in (a) cannot hit n = 4 mod 8.
        assert n % 8 == 4
        for d in range(1, n // 4 + 1):
            t, rem = divmod(n, 4 * d + 2)
            p = t - 1
            if not rem and p % 4 == 1 and prime_power(p):
                a.append(dict(n=n, d=d, p=p, excluded_by_parity=d > 1 and d % 2 == 1))
        for k in (2, 4, 8):
            s, rem = divmod(n // 4 - k - 1, 2 * k)
            q = 2 * k * s + 1
            if not rem and s >= 1 and prime_power(q):
                sufficient = any(x % 2 and prime_power(x) for x in (s, 2*s+1))
                b.append(dict(n=n, k=k, s=s, q=q, W=[4*s+4, 4*s+2],
                              sufficient_prime_power=sufficient))
    return dict(source="https://arxiv.org/html/2612.25699v1", theorem="1.3",
                orders_screened=gaps, part_a=a, part_b=b)


if __name__ == "__main__":
    with (ROOT / "results/gap_report.csv").open(encoding="utf8", newline="") as inp:
        gaps = [int(row["order"]) for row in csv.DictReader(inp) if row["status"] in ("unresolved", "witness_mod256")]
    report = screen(gaps)
    out = ROOT / "results/three_entry_20261217.json"
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8", newline="\n")
    print(len(gaps), report["part_a"], report["part_b"])
