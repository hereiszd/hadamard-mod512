"""Exact D-channel obstructions when the retained multiplier has odd order."""
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
from orbit_sections import cycles,receipt,prime_case

OUT = Path('results/odd_axis_20261217.json')


def axis(m,p,a,anti):
    orbs = cycles((p,),lambda t:(a*t[0]%p,))
    r,k = len(orbs[1]),len(orbs)-1
    assert r%2 and all(len(c)==r for c in orbs[1:])
    f,q = m//p,2*m+1
    target = q-2*f
    # Odd order makes the projected D of every swap word zero.
    # D_X is constant on each orbit. It is odd in the anti case.
    values = range(-min(f,isqrt(target//r)),min(f,isqrt(target//r))+1)
    values = [v for v in values if not anti or v%2]
    lags = sorted({min(min(t[0],p-t[0]) for t in c) for c in orbs[1:]})
    count = Counter()
    passed = []
    def visit(rest,energy,row):
        if rest:
            for v in values:
                if r*v*v<=energy:
                    visit(rest-1,energy-r*v*v,(*row,v))
            return
        d = 1-r*sum(row)
        if abs(d)>f or d*d!=energy or (anti and not d%2):
            return
        count[0]+=1
        arr = [0]*p
        for v,c in zip((d,*row),orbs):
            for (j,) in c:
                arr[j]=v
        for t in lags:
            if sum(a*b for a,b in zip(arr,arr[t:]+arr[:t]))!=-2*f:
                return
            count[t]+=1
        passed.append((d,*row))
    visit(k,target,())
    return dict(order=4*q,axis=p,multiplier=a,x_anti=anti,orbits=[c[0][0] for c in orbs],
                length=r,fibre=f,energy=target,lags=[0,*lags],counts=[count[t] for t in [0,*lags]],
                passed=passed,row_excluded=not passed,column_excluded=not passed)


def study():
    odd = [axis(989,43,a,True) for a in (9,4)]+[axis(1443,37,7,False),axis(1443,13,3,False)]
    for row in odd:
        print(row['order'],row['axis'],row['multiplier'],row['counts'],flush=True)
    even = [prime_case((3,13,37),(2,2,a),axes) for a,axes in [(2,(0,1,2)),(3,(1,))]]
    return dict(odd=odd,even=even)


if __name__=='__main__':
    receipt(OUT,study())
