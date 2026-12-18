"""Read only the order columns of Tables 4.1 and 4.2, arXiv:2612.27940v1."""
import csv
import html
import json
import re
import urllib.request
from pathlib import Path

url = 'https://arxiv.org/html/2612.27940v1'
with urllib.request.urlopen(url, timeout=30) as response:
    page = response.read().decode('utf8')


def orders(table):
    block = page.split('<figure id="S4.T' + str(table) + '"')[1].split('</figure>')[0]
    result = []
    for row in re.findall(r'<tr\b[^>]*>(.*?)</tr>', block, re.S):
        cells = re.findall(r'<td\b[^>]*>(.*?)</td>', row, re.S)
        for cell in (cells[-1:] if table == 1 else cells[::2]):
            words = html.unescape(re.sub(r'<[^>]*>', ' ', cell))
            result.extend(sorted(set(int(x) for x in re.findall(r'\b\d{3,4}\b', words))))
    return sorted(result)


a, b = orders(1), orders(2)
union = set(a + b)
print(len(a), len(b), len(union), sorted(set(a) & set(b)), sorted(n for n in union if n % 8))
assert (len(a), len(b), len(union)) == (11, 70, 79)
with open('results/gap_report.csv', encoding='utf8') as f:
    bases = {int(row['order']) for row in csv.DictReader(f)}
assert len(bases) == 1422
report = dict(source=url, table_4_1=a, table_4_2=b, repeated=sorted(set(a) & set(b)),
              distinct=len(union), multiples_of_eight=sum(n % 8 == 0 for n in union),
              finite_base_intersection=sorted(union & bases))
print(report['finite_base_intersection'])
Path('results/verma_symmetric_20261218.json').write_text(
    json.dumps(report, indent=2) + '\n', encoding='utf8', newline='\n')
