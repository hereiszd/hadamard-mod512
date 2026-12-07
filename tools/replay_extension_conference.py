"""Generate and verify Paley symmetric conference seeds over extension fields."""

from functools import cache
from itertools import product

import numpy as np

from reduction import prime_power
from replay_marked_progressions import conference_rows, paley_seed_grams


def divides(dividend, divisor, prime):
    remainder = list(dividend)
    degree = len(divisor)-1
    for i in range(len(remainder)-1, degree-1, -1):
        factor = remainder[i] % prime
        for j in range(degree):
            remainder[i-degree+j] -= factor * divisor[j]
    return all(value % prime == 0 for value in remainder[:degree])


def irreducible_polynomial(prime, exponent):
    small = [(c, *tail, 1) for degree in range(1, exponent//2+1)
             for c in range(1, prime) for tail in product(range(prime), repeat=degree-1)]
    for tail in product(range(prime), repeat=exponent-1):
        for c in range(1, prime):
            candidate = (c, *tail, 1)
            if not any(divides(candidate, divisor, prime) for divisor in small):
                return candidate
    raise ValueError("no irreducible polynomial was found")


@cache
def field_character(q):
    parameters = prime_power(q)
    if not parameters or q % 2 == 0 or parameters[1] == 1:
        raise ValueError("an odd nonprime field order is required")
    prime, exponent = parameters
    modulus = irreducible_polynomial(prime, exponent)
    scale = np.array([prime**k for k in range(exponent)], dtype=np.int64)
    digits = np.arange(q)[:, None] // scale % prime
    squared = np.zeros((q, 2*exponent-1), dtype=np.int64)
    for i, j in product(range(exponent), repeat=2):
        squared[:, i+j] += digits[:, i] * digits[:, j]
    for i in range(2*exponent-2, exponent-1, -1):
        squared[:, i-exponent:i] -= (squared[:, i, None] % prime) * modulus[:-1]
    squares = np.unique((squared[:, :exponent] % prime) @ scale)
    if len(squares) != (q+1)//2 or squares[0] != 0:
        raise ValueError("the extension does not have the expected squares")
    char = np.full(q, -1, dtype=np.int64)
    char[squares] = 1
    char[0] = 0
    return prime, modulus, scale, digits, char


def seed_rows(q, rows):
    if prime_power(q) == (q, 1):
        return conference_rows(q, rows)
    prime, _, scale, digits, char = field_character(q)
    if q % 4 != 1:
        raise ValueError("a symmetric extension-field conference requires q = 1 modulo 4")
    fields = digits[np.arange(q+1) % q]
    array = char[((fields[None, :, :] - fields[rows, None, :]) % prime) @ scale].astype(np.int8)
    array[:, 0] = 1
    array[rows == 0] = 1
    array[rows == 0, 0] = 0
    return array


def seed_grams(q):
    if prime_power(q) == (q, 1):
        return paley_seed_grams("II", q)
    prime, modulus, scale, digits, char = field_character(q)
    if q % 4 != 1 or char.sum() or not np.array_equal(char, char[(-digits % prime) @ scale]):
        raise ValueError("the extension character is unbalanced or asymmetric")
    result = {}
    # Scaling by any nonzero field element reduces a shift to +1 or -1.
    for side, sign in (("rows", 1), ("columns", -1)):
        shifted = digits.copy()
        shifted[:, 0] = (shifted[:, 0]+sign) % prime
        if char @ char != q-1 or char @ char[shifted @ scale] != -1:
            raise ValueError(f"the extension seed failed the {side} character identity")
        result[side] = {"seed_paley_type": "II", "seed_field": q, "seed_field_polynomial": list(modulus),
                        "seed_character_correlation": -1, "seed_gram_exact": True}
    return result
