"""Correlation coefficients for quadratic-character sign fibres."""

from itertools import combinations, product


SIGNS_SPLIT = list(product((1,-1),repeat=4))
TYPES = [((b+c)//2,(b-c)//2,a-(b+c)//2,e-b) for a,b,c,e in SIGNS_SPLIT]
UNSPLIT = [i for i,(_,b,_,e) in enumerate(SIGNS_SPLIT) if b==e]


def terms(left, right, inner, character_at_minus_one=-1):
    u,v,d,e = TYPES[left]
    s,w,f,g = TYPES[right]
    return (
        inner*u*s+u*(f+g)+(d+e)*s-v*w,
        inner*v*w+d*f+e*g,
        d*w+character_at_minus_one*v*f,e*w,character_at_minus_one*v*g,d*g,e*f,
    )


def check_unsplit_template(outer, inner, words, modulus):
    """Check all shifts symbolically for the cyclic outer group and the inner character."""
    if outer<1 or outer%2!=1 or inner%2!=1 or len(words)!=4 or any(
        len(word)!=outer or any(i not in UNSPLIT for i in word) for word in words
    ):
        raise ValueError("invalid unsplit quadratic-fibre template")
    character_at_minus_one = -1 if inner%4==3 else 1
    for shift in range(outer//2+1):
        coefficients = [terms(word[x],word[(x+shift)%outer],inner,character_at_minus_one)[:3]
                        for word in words for x in range(outer)]
        x,k,y = map(sum,zip(*coefficients,strict=True))
        expected = 0 if shift else 4*outer*inner
        if (x+k-expected)%modulus or (x+y)%modulus or (x-y)%modulus:
            return False
    return True


def inner_shift_patterns(inner, split):
    if not split:
        return [(1,1,0,0,0,0,0),(1,0,1,0,0,0,0),(1,0,-1,0,0,0,0)]
    two = -1 if inner%8==3 else 1
    return [(1,1,0,1,-1,0,0),(1,0,1,two,0,1,0),(1,0,-1,0,-two,0,1),
            *((1,0,y,z,w,0,0) for y,z,w in product((1,-1),repeat=3))]


def check_split_template(outer, inner, words, modulus):
    if (outer<1 or outer%2!=1 or inner%4!=3 or len(words)!=4 or
            any(len(word)!=outer or any(not 0<=i<16 for i in word) for word in words)):
        raise ValueError("invalid split quadratic-fibre template")
    patterns = inner_shift_patterns(inner,True)
    for s in range(outer//2+1):
        coefficients = [terms(word[x],word[(x+s)%outer],inner)
                        for word in words for x in range(outer)]
        total = tuple(map(sum,zip(*coefficients,strict=True)))
        for j,pattern in enumerate(patterns):
            expected = 4*outer*inner if s==0 and j==0 else 0
            if (sum(a*b for a,b in zip(total,pattern,strict=True))-expected)%modulus:
                return False
    return True


def amicable(outer,inner,words,split,modulus):
    """Check pairwise amicability of the four group-developed matrices."""
    patterns = inner_shift_patterns(inner,split)
    character_at_minus_one = -1 if inner%4==3 else 1
    for a,b in combinations(words,2):
        for s in range(outer//2+1):
            differences = []
            for x in range(outer):
                y = (x+s)%outer
                differences.append([left-right for left,right in zip(
                    terms(a[x],b[y],inner,character_at_minus_one),
                    terms(b[x],a[y],inner,character_at_minus_one),strict=True)])
            total = tuple(map(sum,zip(*differences,strict=True)))
            if any(sum(a*b for a,b in zip(total,pattern,strict=True))%modulus for pattern in patterns):
                return False
    return True
