"""Replay normalized sign cores on cyclic extensions of products of prime fields."""

import argparse
import json
from itertools import product
from math import prod
from pathlib import Path

import numpy as np

from build_controls import check_matrix
from replay_conference_factors import field_labels
from search_2876 import words_for
from search_native_difference_cores import search_classes


class SemidirectCore:
    def __init__(self, complement, primes, multipliers, indices, conjugation_invariant=True):
        if not all(pow(r, complement, p) == 1 for p, r in zip(primes, multipliers, strict=True)):
            raise ValueError("the multipliers do not define a cyclic action")
        self.group = (complement, *primes)
        self.order = prod(self.group) + 1
        if self.order % 8 != 4:
            raise ValueError("the order must be four modulo eight")
        self.points = np.indices(self.group, dtype=np.int64).reshape(len(self.group), -1).T
        self.primes = np.asarray(primes, dtype=np.int64)
        self.action = np.array([[pow(r, b, p) for p, r in zip(primes, multipliers, strict=True)]
                                for b in range(complement)], dtype=np.int64)

        layers = self.points[:, 0]
        parts = [layers]
        for position, (prime, multiplier, index) in enumerate(zip(primes, multipliers, indices, strict=True), 1):
            _, labels = field_labels(prime, index)
            tags = labels[self.points[:, position]]
            # Conjugation by the additive subgroup is transitive on this
            # coordinate whenever the current layer acts nontrivially on it.
            if conjugation_invariant:
                tags = np.where(self.action[layers, position-1] == 1, tags, 0)
            parts.append(tags)
        _, self.labels = np.unique(np.asarray(parts).T, axis=0, return_inverse=True)
        self.width = int(self.labels.max()) + 1
        self.sizes = np.bincount(self.labels)
        self.reps = np.unique(self.labels, return_index=True)[1][1:]
        self.spec = {"order": self.order, "group": list(self.group), "modulus": 512,
                     "complement": complement, "primes": list(primes), "multipliers": list(multipliers),
                     "indices": list(indices), "conjugation_invariant": conjugation_invariant}

    def multiply(self, left, right):
        left, right = self.points[left], self.points[right]
        b, d = left[..., 0], right[..., 0]
        b, d = np.broadcast_arrays(b, d)
        w = (left[..., 1:] + self.action[b] * right[..., 1:]) % self.primes
        return np.ravel_multi_index(((b+d) % self.group[0], *np.moveaxis(w, -1, 0)), self.group)

    def inverse(self, points):
        points = self.points[points]
        b = -points[..., 0] % self.group[0]
        w = -self.action[b] * points[..., 1:] % self.primes
        return np.ravel_multi_index((b, *np.moveaxis(w, -1, 0)), self.group)

    def search(self, stop):
        all_points = np.arange(self.order - 1)
        classes = self.width * self.labels
        counts = []
        for shifts in (self.multiply(self.reps[:, None], all_points), self.multiply(all_points, self.reps[:, None])):
            for shifted in shifts:
                counts.append(np.bincount(classes + self.labels[shifted], minlength=self.width**2)
                              .reshape(self.width, self.width))
        return search_classes(self.spec, counts, self.sizes, stop)

    def replay(self, mask):
        if not 0 <= mask < 1 << self.width:
            raise ValueError("the support mask is out of range")
        points = np.arange(self.order - 1)
        word = words_for([mask], self.labels)[0].astype(np.int8)
        full = np.ones((self.order, self.order), dtype=np.int8)
        full[1:, 1:] = word[self.multiply(self.inverse(points)[:, None], points)]
        report = check_matrix(full)
        if not all(report[side]["mod512"] for side in ("rows", "columns")):
            raise ValueError("the full sign matrix fails a Gram check")
        return report


def scopes(orbit_cap, conjugation_invariant=True):
    groups = ((3, (7, 11, 13), ((2, 1, 1), (1, 1, 3), (2, 1, 3), (2, 1, 9))),
              (3, (29, 61), ((1, 13),)),
              (5, (5, 211), ((1, 107),)))
    for complement, primes, actions in groups:
        divisors = [[k for k in range(1, p) if (p-1) % k == 0] for p in primes]
        for action in actions:
            for indices in product(*divisors):
                sizes = [d+1 for d in indices]
                passive = prod(size for size, r in zip(sizes, action, strict=True)
                               if r == 1 or not conjugation_invariant)
                if prod(sizes) + (complement-1)*passive <= orbit_cap:
                    yield SemidirectCore(complement, primes, action, indices, conjugation_invariant)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orbit-cap", type=int, default=19, choices=range(1, 25))
    parser.add_argument("--full-layers", action="store_true", help="retain each multiplicative class in every layer")
    parser.add_argument("--stop-file", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    receipts = []
    for scope in scopes(args.orbit_cap, conjugation_invariant=not args.full_layers):
        if args.stop_file.exists():
            break
        receipt = scope.search(args.stop_file.exists)
        if receipt["status"] == "CORRELATION_MATCH":
            args.output.with_suffix(".candidate.json").write_text(json.dumps(receipt) + "\n", encoding="utf-8")
            receipt.update(full_matrix=scope.replay(receipt["mask"]), status="PROVED")
        receipts.append(receipt)
    pending = args.output.with_suffix(".tmp")
    pending.write_text(json.dumps(receipts, indent=2) + "\n", encoding="utf-8")
    pending.replace(args.output)
    for status in ("PROVED", "EXCLUDED", "CHECKPOINT"):
        print(status, sum(receipt["status"] == status for receipt in receipts))


if __name__ == "__main__":
    main()
