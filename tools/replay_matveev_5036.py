"""Verify the two integer Grams of Yuriy Matveev's order-5036 matrix."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from replay_verma_nine import check

N = 5036
DOI = '10.5281/zenodo.25303706'
SOURCE = Path('data/sources/matveev5036/H_5036.npz')
OUT = Path('results/matveev_5036_exact_20261217.json')
ARCHIVE = '9a228c7f6ad5e145d7d51ddd7486b06b25df9e37ea89f19e47c9880bf8b4c4f9'
TEXT = '28bb4a4ca2b51666e6a71e9f6e9b11d303c691c83666e68a0ab4c5db2daa63e1'


def study():
    if sha256(SOURCE.read_bytes()).hexdigest()!=ARCHIVE:
        raise ValueError('published NPZ hash mismatch')
    with np.load(SOURCE,allow_pickle=False) as z:
        if z.files!=['H']:
            raise ValueError('unexpected archive members')
        H = z['H']
    if H.shape!=(N,N) or H.dtype!=np.int8 or not ((H==1)|(H==-1)).all():
        raise ValueError('invalid sign matrix')
    if not (H[0]==1).all() or not (H[:,0]==1).all():
        raise ValueError('not normalized')
    text = np.empty((N,N+1),dtype=np.uint8)
    text[:,:-1] = 44-H
    text[:,-1] = 10
    if sha256(text.tobytes()).hexdigest()!=TEXT:
        raise ValueError('reconstructed LF text disagrees with published hash')
    rows = np.packbits(H<0,axis=1,bitorder='little')
    columns = np.packbits(H.T<0,axis=1,bitorder='little')
    return dict(order=N,status='verified_exact',source=OUT.as_posix(),
                construction='Yuriy Matveev, Hadamard Matrix of Order 5036',doi=DOI,
                license='CC BY 4.0',source_url='https://zenodo.org/records/25303706/files/H_5036.npz',
                npz_sha256=ARCHIVE,ascii_sha256=TEXT,normalized=True,
                matrix_sha256=sha256(rows.tobytes()).hexdigest(),
                rows=check(rows,N),columns=check(columns,N),rows_gcd=0,columns_gcd=0)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--write',action='store_true')
    data = study()
    if p.parse_args().write:
        OUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8',newline='\n')
    elif json.loads(OUT.read_bytes())!=data:
        raise ValueError('5036 receipt mismatch')
    print(data['rows'],data['columns'])
