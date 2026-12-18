"""Run from the repository root. No downloads unless --download is set."""
import argparse, hashlib, json, gzip, urllib.request
from pathlib import Path
def check(data, expected, name):
    if hashlib.sha256(data).hexdigest()!=expected:
        raise ValueError('SHA-256 mismatch for '+str(name))
a=argparse.ArgumentParser()
g=a.add_mutually_exclusive_group()
g.add_argument('--download',action='store_true')
g.add_argument('--from-dir',type=Path,help='folder containing the PNG and txt.gz files')
o=a.parse_args()
items=json.loads(Path('results/math74_external_20261218.json').read_text('utf8'))
for item in items:
    p=Path(item['path'])
    if not p.exists():
        if o.from_dir:
            data=(o.from_dir/p.name).read_bytes()
        elif o.download:
            with urllib.request.urlopen(item['url'],timeout=120) as response:
                data=response.read()
            check(data,item['download_sha256'],item['url'])
            if p.suffix=='.gz':
                data=gzip.compress(data,compresslevel=9,mtime=0)
        else:raise SystemExit('Missing '+str(p)+' (see README.md)')
        check(data,item['sha256'],p)
        p.parent.mkdir(exist_ok=True,parents=True)
        p.write_bytes(data)
    check(p.read_bytes(),item['sha256'],p)
print('External files verified:',len(items))
