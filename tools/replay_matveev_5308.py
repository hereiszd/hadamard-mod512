"""Verify the two integer Grams of Yuriy Matveev's order-5308 matrix."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from replay_verma_nine import check

N = 5308
DOI = '10.6084/m9.figshare.35366776.v1'
SOURCE = Path('data/sources/matveev5308/H_5308.npz')
OUT = Path('results/matveev_5308_exact_20261218.json')
ARCHIVE = 'b314c91177daef4b86562bd3f9de9ba55a09993965ca0a28b6e45827595c41ad'
TEXT = 'c58bf0a7c5a1717e3e4c8de0d57dd335207e530206ea9732f6716e98f072a8b5'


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
                construction='Yuriy Matveev, Verified Normalized Hadamard Matrix of Order 5308',doi=DOI,
                license='CC BY 4.0',source_url='https://ndownloader.figshare.com/files/72711151',
                npz_sha256=ARCHIVE,ascii_sha256=TEXT,normalized=True,
                matrix_sha256=sha256(rows.tobytes()).hexdigest(),
                columns_sha256=sha256(columns.tobytes()).hexdigest(),
                rows=check(rows,N),columns=check(columns,N),rows_gcd=0,columns_gcd=0)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--write',action='store_true')
    data = study()
    if p.parse_args().write:
        OUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8',newline='\n')
    elif json.loads(OUT.read_bytes())!=data:
        raise ValueError('5308 receipt mismatch')
    print(data['rows'],data['columns'])
