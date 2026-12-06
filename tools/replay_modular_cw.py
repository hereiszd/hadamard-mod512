"""Replay a Cooper-Wallis product from an amicable modular fibre certificate."""

import argparse
import json
from pathlib import Path

import numpy as np

from build_controls import check_matrix, gos_array
from fibre_correlations import SIGNS_SPLIT, amicable, check_split_template, check_unsplit_template
from reduction import MODULUS, prime_power
from replay_marked_progressions import prime_character
from search_2876 import group_tables


SIGNED = ((1,2,3,4),(-2,1,-4,3),(-3,4,1,-2),(-4,-3,2,1))


def t_rows(length,path):
    if path is None:
        if length==3:
            a = np.vstack((np.eye(3,dtype=np.int8),np.zeros((1,3),dtype=np.int8)))
        else:
            a = np.asarray([[1,0,0,0,0],[0,1,1,0,0],[0,0,0,1,-1],[0,0,0,0,0]],dtype=np.int8)
    else:
        sign = {"+":1,"-":-1,"0":0}
        a = np.asarray([[sign[c] for c in row] for row in path.read_text(encoding="ascii").splitlines()],dtype=np.int8)
    if a.ndim!=2 or a.shape[0]!=4 or not np.all(np.count_nonzero(a,axis=0)==1) or any(
        np.sum(a*np.roll(a,s,axis=1)) for s in range(1,a.shape[1])
    ):
        raise ValueError("T rows do not partition the group with exactly zero off-shift correlation")
    return a


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outer",type=int,default=3)
    parser.add_argument("--inner",type=int,default=43)
    parser.add_argument("--t",type=int,choices=(3,5),default=3)
    parser.add_argument("--t-file",type=Path)
    parser.add_argument("--templates",type=Path,default=Path("results/product_fibre_templates.json"))
    parser.add_argument("--symbolic",action="store_true")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    p,q = args.outer,args.inner
    power = prime_power(q)
    if q%4!=3 or not power or (power[1]!=1 and not args.symbolic):
        parser.error("full replay uses a prime inner order of 3 modulo 4, and symbolic replay accepts prime powers")
    cases = json.loads(args.templates.read_bytes())
    for case in cases:
        if case["status"]=="PROVED" and case["outer"]==p and case["inner_mod512"]==q%MODULUS:
            break
    else:
        raise ValueError("no matching product template")
    split = case.get("split_inner",False)
    check = check_split_template if split else check_unsplit_template
    if not check(p,q,case["types"],MODULUS) or not amicable(p,q,case["types"],split,MODULUS):
        raise ValueError("the modular fibre certificate is not an amicable quadruple")
    t = t_rows(args.t,args.t_file)
    order = 4*t.shape[1]*p*q
    record = {"order":order,"t_matrix_order":t.shape[1],"fibre_group":[p,q],
              "template_source":args.templates.as_posix(),"status":"PROVED"}
    if not args.symbolic:
        chi = prime_character(q)
        labels = np.where(chi>0,1,2)
        labels[0] = 0
        if split:
            labels[1] = 3
        words = np.asarray(SIGNS_SPLIT,dtype=np.int8)[case["types"]][:,:,labels].reshape(4,-1)
        arrays = np.asarray([[np.sign(k)*words[abs(k)-1] for k in row] for row in SIGNED],dtype=np.int8)
        c = np.einsum("kv,kjw->jvw",t,arrays).reshape(4,-1)
        plus,inverse = group_tables((t.shape[1],p,q))
        full = check_matrix(gos_array(c,plus[inverse],inverse))
        if full["order"]!=order or any(not full[k]["mod512"] for k in ("rows","columns")):
            raise ValueError("the full Cooper-Wallis product does not pass both Gram checks")
        record.update(status="VERIFIED",full_matrix=full)
    args.output.write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in record.items() if k!="full_matrix"}))


if __name__=="__main__":
    main()
