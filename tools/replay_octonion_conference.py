"""Check the octonion coefficients and both Grams of symmetric coset words."""

from functools import cache
from itertools import combinations_with_replacement
from math import prod

import numpy as np

from replay_conference_factors import product_class_counts
from search_2876 import group_tables, orbit_labels, words_for


def conjugate(x):
    result = -x.copy()
    result[0] = x[0]
    return result


def multiply(x, y):
    if len(x) == 1:
        return x*y
    a, b = np.split(x, 2)
    c, d = np.split(y, 2)
    return np.concatenate((multiply(a, c) - multiply(conjugate(d), b),
                           multiply(d, a) + multiply(b, conjugate(c))))


@cache
def coefficients():
    eye = np.eye(8, dtype=np.int16)
    arrays = np.stack([np.column_stack([multiply(u, v) for v in eye]) for u in eye])
    if not np.all(np.abs(arrays).sum(axis=0) == 1):
        raise ValueError("the octonion coordinates do not partition an eight-word array")
    for side, oriented in (("rows", arrays), ("columns", arrays.transpose(0, 2, 1))):
        for i, j in combinations_with_replacement(range(8), 2):
            left, right = oriented[i], oriented[j]
            gram = left @ right.T + right @ left.T
            if not np.array_equal(gram, 2 * (i == j) * eye):
                raise ValueError(f"incorrect octonion coefficient {side} identity")
    return arrays.astype(np.int8)


def octonion_array(words, differences, inverse):
    if not np.array_equal(words, words[:, inverse]):
        raise ValueError("the octonion words must be symmetric")
    return np.einsum("kij,kxy->ixjy", coefficients(), words[:, differences], optimize=True).reshape(
        8*len(inverse), 8*len(inverse))


def octonion_patch_grams(spec, corner, norm, modulus):
    p, fields, masks = (spec[key] for key in ("p", "group", "masks"))
    if (p <= 1 or p % (modulus//2) != 1 or prod(fields) != p or not fields
            or len(masks) != 8 or any(spec.get("shifts", ()))):
        raise ValueError("invalid symmetric octonion patch specification")
    if indices := spec.get("coset_indices"):
        fields = spec.get("field_orders", fields)
        width = prod(k+1 for k in indices)
        if len(fields) != len(indices) or not 1 < width < 64 or any(not 0 <= m < (1<<width) for m in masks):
            raise ValueError("invalid factored octonion orbit family")
        counts, inverse, sizes = product_class_counts(fields, indices)
        words = words_for(masks, np.arange(width)).astype(np.int64)
        sums = words @ sizes
        correlations = {"rows": np.einsum("sxy,kx,ky->s", counts, words, words),
                        "columns": np.einsum("sxy,kx,ky->s", counts[inverse], words, words)}
    else:
        group, labels = orbit_labels(p, spec["index"])
        if list(group) != fields or any(not 0 <= m < (1<<(int(labels.max())+1)) for m in masks):
            raise ValueError("invalid octonion orbit family")
        plus, inverse = group_tables(group)
        words = words_for(masks, labels).astype(np.int64)
        sums = words.sum(axis=1)
        correlations = {"rows": np.einsum("ksx,kx->s", words[:, plus], words),
                        "columns": np.einsum("ksx,kx->s", words[:, plus[inverse]], words)}
    if not np.array_equal(words, words[:, inverse]):
        raise ValueError("the octonion words must be symmetric on the full group")
    expected = (8*p - norm) % modulus
    arrays = coefficients().astype(np.int64)
    grams = {}
    for side, oriented, target in (("rows", arrays, corner), ("columns", arrays.transpose(0, 2, 1), corner.T)):
        line_sums = np.einsum("k,kij->ij", sums, oriented)
        correction = line_sums - p*target.astype(np.int64)
        if np.any(correction % (modulus//2)) or any(np.any(correction.sum(axis=i) % modulus) for i in (0, 1)):
            raise ValueError(f"the octonion patch failed its {side} constant-vector Gram")
        corr = correlations[side]
        if corr[0] != 8*p or np.any(corr[1:] % modulus != expected):
            raise ValueError(f"the octonion patch failed its {side} Gram on some shift")
        grams[side] = {"shift_count": p, "diagonal_block_count": 8, "off_diagonal_block_count": 28,
                       "octonion_coefficient_identity_exact": True, f"patch_nonzero_shift_mod{modulus}": expected}
    return sums.tolist(), grams


def octonion_grams(spec, corner, q):
    sums, grams = octonion_patch_grams(spec, corner, q-1, 256)
    for side in grams.values():
        side["conference_orthogonal_complement_gram_mod256"] = q % 256
    return sums, grams
