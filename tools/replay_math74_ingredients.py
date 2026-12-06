"""Replay T matrices and Williamson inputs from Hadamard Matrix Explorer 65."""

import argparse
import io
import json
import re
from hashlib import sha256
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import numpy as np

from replay_additional_exact import cooper_wallis, t_matrices, words
from replay_classical_gs import group_paf


BASE = "https://www.math74.com/Hadamard/Data/"
ARCHIVE = "Hadamard-Data.zip"
ARCHIVE_SHA256 = "ed80c4a79c5f1639dc849dd609f3a9a8a7d98ec61c8eef7dfb8f24dfd3108098"
SOURCES = {
    "T-sequences.txt": ("T", "9564a5d9beb8a44e129dc0ba3e17d1a3c9e4a352af4c0e8ee7bb99aebc438a6b"),
    "T-matrices.txt": ("TM", "e146b1e072feb4d5462adda00390d3d95e4c3f74ba43872c15ee6232d14447bf"),
    "Williamson.txt": ("W", "5088ac3712ba02c2a12d275f81a13609ab423a69bbd5428829b5e5a4ed37ae67"),
    "Williamson-type.txt": ("WT", "91ae83d83c6e45e5ac32b005382c128af55b5dd31db848b291c06f6312ea49d5"),
}


def read_sets(data, tag):
    lines = [line for line in data.decode("utf-8").splitlines()
             if line.strip() and not line.startswith("#")]
    if len(lines)%5:
        raise ValueError(f"incomplete sets in {tag}")
    for offset in range(0,len(lines),5):
        header, *rows = lines[offset:offset+5]
        item = re.fullmatch(rf"{tag}\((\d+)\)\s+(.+)",header)
        if item is None:
            raise ValueError(f"unexpected set header {header!r}")
        order = int(item[1])
        pairs = [row.split() for row in rows]
        labels = ["T1","T2","T3","T4"] if tag in ("T","TM") else list("ABCD")
        if [label for label,_ in pairs] != labels or any(len(row)!=order for _,row in pairs):
            raise ValueError(f"inconsistent rows for {tag}({order})")
        yield order, [row for _,row in pairs]


def check_set(order, rows, tag):
    if tag in ("T","TM"):
        t_matrices(rows)
        return
    if tag == "WT":
        cooper_wallis({"construction":"cooper-wallis-near-williamson",
                       "t_matrices":["+","0","0","0"],"near_williamson":rows,
                       "t":1,"w":order,"order":4*order})
        return
    signs = words(rows)
    if np.any(signs[:,1:]!=signs[:,1:][:,::-1]) or group_paf(signs,[order]) != [4*order]+[0]*(order-1):
        raise ValueError(f"Williamson conditions failed at order {order}")


def replay(archive):
    if sha256(archive).hexdigest()!=ARCHIVE_SHA256:
        raise ValueError("Math74 archive does not match the pinned version")
    result = {"archive":{"url":BASE+ARCHIVE,"sha256":ARCHIVE_SHA256},
              "files":{},"t_matrices":{},"williamson_type":{}}
    with ZipFile(io.BytesIO(archive)) as source:
        for filename,(tag,digest) in SOURCES.items():
            item = next((name for name in source.namelist() if name.rsplit("/",1)[-1]==filename),None)
            if item is None:
                raise ValueError(f"missing {filename} in Math74 archive")
            data = source.read(item)
            if sha256(data).hexdigest()!=digest:
                raise ValueError(f"unexpected source digest for {filename}")
            sets = list(read_sets(data,tag))
            category = "t_matrices" if tag in ("T","TM") else "williamson_type"
            for order,rows in sets:
                check_set(order,rows,tag)
                result[category].setdefault(order,{
                    "source":BASE+filename,"entry":f"{tag}({order})",
                })
            result["files"][filename] = {"sha256":digest,"sets_verified":len(sets)}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,help="local copy of the pinned Math74 archive")
    parser.add_argument("--output",type=Path,default=Path("results/math74_ingredients_replay.json"))
    args = parser.parse_args()
    if args.archive is None:
        request = Request(BASE+ARCHIVE,headers={"User-Agent":"mod512-hadamard-research/1.0"})
        with urlopen(request,timeout=30) as response:
            data = response.read()
    else:
        data = args.archive.read_bytes()
    result = replay(data)
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"t_matrices":len(result["t_matrices"]),"williamson_type":len(result["williamson_type"])}))


if __name__ == "__main__":
    main()
