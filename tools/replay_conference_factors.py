"""Exact Gram checks on products of prime-field multiplicative cosets."""

from functools import cache
from itertools import combinations_with_replacement
from math import prod

import numpy as np

from build_controls import gos_array
from reduction import prime_power
from replay_extension_conference import field_character
from search_2876 import coset_labels, group_tables, words_for
from search_paley_two_rank4 import primitive_root


@cache
def field_labels(q, index):
    params = prime_power(q)
    if not params or q % 2 == 0:
        raise ValueError("the coset count requires an odd prime power")
    p, e = params
    if e == 1:
        return (q,), coset_labels(q, primitive_root(q), index)
    if index != 2:
        raise ValueError("extension fields currently use quadratic cosets")
    _, _, _, _, char = field_character(q)
    return (p,)*e, np.where(char < 0, 2, char).astype(np.int16)


def product_labels(fields, indices):
    dims = ()
    labels = np.zeros(1, dtype=np.int16)
    for q, index in zip(fields, indices, strict=True):
        group, inner = field_labels(q, index)
        dims += group
        labels = ((index+1)*labels[:, None]+inner[None, :]).ravel()
    return dims, labels


@cache
def class_counts(q, index=2):
    group, labels = field_labels(q, index)
    width = index+1
    reps = np.array([np.flatnonzero(labels == i)[0] for i in range(width)])
    if len(group) == 1:
        shifted = labels[(np.arange(q)[None, :] + reps[:, None]) % q]
        opposite = (-reps) % q
    else:
        p, _, scale, digits, _ = field_character(q)
        shifted = labels[((digits[None, :, :]+digits[reps, None, :]) % p) @ scale]
        opposite = (-digits[reps] % p) @ scale
    counts = np.array([np.bincount(width*labels.astype(np.int64) + shift, minlength=width**2).reshape(width, width)
                       for shift in shifted])
    return counts, labels[opposite], np.bincount(labels)


def product_class_counts(fields, indices):
    counts, inversion, sizes = np.ones((1, 1, 1), dtype=np.int64), np.zeros(1, dtype=int), np.ones(1, dtype=int)
    for q, index in zip(fields, indices, strict=True):
        right, negative, right_sizes = class_counts(q, index)
        width = len(sizes) * len(right_sizes)
        # Independently multiplying by subgroup units preserves both labels.
        # It carries each representative to every shift in that class.
        counts = np.einsum("sij,tkl->stikjl", counts, right).reshape(width, width, width)
        inversion = ((index+1)*inversion[:, None]+negative[None, :]).ravel()
        sizes = np.outer(sizes, right_sizes).ravel()
    return counts, inversion, sizes


def sample_blocks(h):
    """Read the word, sign and orientation of each G-S block at group zero."""
    words = np.arange(1, 3*h + 1).reshape(h, 3)
    plus, inverse = group_tables((3,))
    diff = plus[inverse]
    array = words[0, diff] if h == 1 else gos_array(words, diff, inverse)
    return array


def gram_side(toy, patterns, corner, counts, inversion, sizes, norm, modulus):
    h = len(patterns)
    p = int(sizes.sum())
    row_zero = np.empty((h, h, len(sizes)), dtype=np.int64)
    for i, j in np.ndindex(h, h):
        a, b = toy[3*i, 3*j:3*j+2]
        word = patterns[(abs(a)-1)//3]
        row_zero[i, j] = np.sign(a) * (word if abs(b) % 3 == 2 else word[inversion])
    correction = row_zero @ sizes - p * corner.astype(np.int64)
    if np.any(correction % (modulus//2)) or any(np.any(correction.sum(axis=i) % modulus) for i in (0, 1)):
        raise ValueError("the factored patch failed the constant-vector Gram")

    residue = (h*p-norm) % modulus
    for i, k in combinations_with_replacement(range(h), 2):
        direct, reverse = np.zeros((2, len(sizes)), dtype=np.int64)
        for j in range(h):
            corr = np.einsum("sxy,x,y->s", counts, row_zero[i, j], row_zero[k, j])
            if k == j:
                corr = corr[inversion]
            group = direct if (i == j) == (k == j) else reverse
            group += corr
        if i == k:
            if direct[0] != h*p or np.any(direct[1:] % modulus != residue):
                raise ValueError("incorrect diagonal Gram block of the factored patch")
        elif np.any((direct-direct[0]) % modulus) or np.any((reverse+direct[0]) % modulus):
            raise ValueError("incorrect off-diagonal Gram block of the factored patch")
    return {"shift_count": p, "diagonal_block_count": h, "off_diagonal_block_count": h*(h-1)//2,
            f"patch_nonzero_shift_mod{modulus}": residue}


def patch_grams(spec, corner, norm, modulus):
    fields, indices = spec.get("field_orders", spec["group"]), spec["coset_indices"]
    width = prod(index+1 for index in indices)
    if (prod(fields) != spec["p"] or not fields or spec["p"] % (modulus//2) != 1
            or len(indices) != len(fields) or not 1 < width < 64 or spec.get("shifts")
            or any(not 0 <= m < (1 << width) for m in spec["masks"])):
        raise ValueError("unsupported factored coset patch")
    counts, inversion, sizes = product_class_counts(fields, indices)
    patterns = words_for(spec["masks"], np.arange(width))
    toy = sample_blocks(len(patterns))
    return (patterns @ sizes).tolist(), {
        "rows": gram_side(toy, patterns, corner, counts, inversion, sizes, norm, modulus),
        "columns": gram_side(toy.T, patterns, corner.T, counts, inversion, sizes, norm, modulus),
    }


def factored_grams(spec, corner, q):
    sums, checks = patch_grams(spec, corner, q-1, 256)
    for gram in checks.values():
        gram["conference_orthogonal_complement_gram_mod256"] = q % 256
    return sums, checks
