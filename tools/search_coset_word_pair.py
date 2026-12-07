"""Match two prime-field coset words with two fixed or anchored words."""

import argparse
import json
from math import comb, gcd, isfinite
from pathlib import Path
from time import monotonic

from reduction import prime_power
from search_paley_two_rank4 import primitive_root


MODULUS = 512


def necklace_count(length, weight):
    fixed = 0
    for shift in range(length):
        cycles = gcd(length, shift)
        cycle_length = length // cycles
        if weight % cycle_length == 0:
            fixed += comb(cycles, weight // cycle_length)
    return fixed // length


def necklaces(coset_supports, weight):
    """Generate one binary mask per rotation orbit, together with its support."""
    length = len(coset_supports)
    digits = [0] * (length + 1)

    def extend(pos, period, remaining, mask, support):
        if not 0 <= remaining <= length - pos + 1:
            return
        if pos > length:
            if length % period == 0:
                yield mask, support
            return
        bit = 1 << (pos - 1)
        coset = coset_supports[pos - 1]
        digits[pos] = digits[pos - period]
        if digits[pos]:
            yield from extend(pos + 1, period, remaining - 1, mask | bit, support | coset)
        else:
            yield from extend(pos + 1, period, remaining, mask, support)
            digits[pos] = 1
            yield from extend(pos + 1, pos, remaining - 1, mask | bit, support | coset)

    yield from extend(1, 1, weight, 0, 0)


def orbit_bits(prime, index):
    root = primitive_root(prime)
    masks = [0] * index
    representatives = [pow(root, j, prime) for j in range(index)]
    position = 1
    for exponent in range(prime - 1):
        masks[exponent % index] |= 1 << position
        position = position * root % prime
    return masks, representatives


def overlap(support, shift, prime):
    return (support & ((support << shift) | (support >> (prime - shift)))).bit_count()


def packed_overlaps(support, representatives, prime, width):
    value = 0
    for shift in reversed(representatives):
        value = (value << width) | overlap(support, shift, prime)
    return value


def rotate(mask, length, shift):
    return ((mask << shift) & ((1 << length) - 1)) | (mask >> (length - shift))


def search(prime, index, profile, stop):
    fixed = [level for level in profile if level in (0, index)][:2]
    full_mask = (1 << index) - 1
    fixed_masks = [0 if level == 0 else full_mask for level in fixed]
    anchored = len(fixed) == 1
    if anchored:
        anchor = next((level for level in profile if 0 < level < index and level in (1, index - 1)), None)
        if anchor is None:
            raise ValueError("a singly fixed profile requires a one-coset word or its complement")
        fixed.append(anchor)
        fixed_masks.append(1 if anchor == 1 else full_mask ^ 1)
    if len(fixed) != 2:
        raise ValueError("the profile requires two fixed words or one fixed word and an anchor")
    active = list(profile)
    for level in fixed:
        active.remove(level)
    active.sort(key=lambda level: necklace_count(index, level), reverse=not anchored)
    orbit = (prime - 1) // index
    word_sum_squares = sum((prime - 2 * orbit * level)**2 for level in profile)
    correlation, remainder = divmod(word_sum_squares - 4 * prime, prime - 1)
    if remainder or correlation % MODULUS:
        raise ValueError("the profile does not give a constant correlation divisible by 512")
    cosets, representatives = orbit_bits(prime, index)
    # Autocorrelation identifies opposite shifts even when their cosets differ.
    shift_classes = index if orbit % 2 == 0 else index // 2
    reps = representatives[:shift_classes]
    fixed_supports = [sum(coset for j, coset in enumerate(cosets) if mask >> j & 1) for mask in fixed_masks]
    total_overlap = (correlation - 4 * prime) // 4 + orbit * sum(profile)
    required = [total_overlap - sum(overlap(s, u, prime) for s in fixed_supports) for u in reps]
    expected = [necklace_count(index, level) for level in active]
    report = {"order": 4 * prime, "prime": prime, "index": index, "modulus": MODULUS,
              "support_profile": profile, "active_levels": active, "fixed_levels": fixed,
              "constant_correlation": correlation,
              "shift_classes": shift_classes, "expected_necklaces": expected,
              "necklaces_checked": [0, 0], "signature_comparisons": 0, "status": "UNKNOWN"}
    if anchored:
        report["anchor_mask"] = fixed_masks[1] << 1
        report["required_overlap_by_shift"] = required
    else:
        report["required_combined_overlap"] = required[0]
    if any(not 0 <= overlap_sum <= orbit * sum(active) for overlap_sum in required):
        return {**report, "status": "EXCLUDED", "obstruction": "overlap_range"}

    width = (2 * prime).bit_length() + 1
    guard = 1 << (width - 1)
    lane_sum = sum(1 << (j * width) for j in range(shift_classes))
    guards = guard * lane_sum
    target = sum((required[j] + guard) << (j * width) for j in range(shift_classes))
    signature_mask = (1 << (width * shift_classes)) - 1
    payload = signature_mask ^ guards
    rotation_tail = width * (shift_classes - 1)
    signatures = {}
    for mask, support in necklaces(cosets, active[0]):
        checked = report["necklaces_checked"][0]
        if checked % 4096 == 0 and stop():
            return report
        signature = packed_overlaps(support, reps, prime, width)
        signatures[signature] = mask
        if anchored:
            # Common multiplication already fixed the anchor, so include
            # every possible relative placement of the first active word.
            for shift in range(1, shift_classes):
                signature = ((signature << width) & signature_mask) | (signature >> rotation_tail)
                signatures[signature] = rotate(mask, index, shift)
        report["necklaces_checked"][0] += 1

    comparisons = 0
    for mask, support in necklaces(cosets, active[1]):
        checked = report["necklaces_checked"][1]
        if checked % 4096 == 0 and stop():
            return {**report, "signature_comparisons": comparisons}
        report["necklaces_checked"][1] += 1
        signature = packed_overlaps(support, reps, prime, width)
        for shift in range(shift_classes):
            # Guard bits prevent borrowing between overlap coordinates.
            remaining = target - signature
            if remaining & guards == guards:
                comparisons += 1
                left = signatures.get(remaining & payload)
                if left is not None:
                    right = rotate(mask, index, shift)
                    masks = (left, right, *fixed_masks)
                    supports = [sum(coset for j, coset in enumerate(cosets) if candidate >> j & 1)
                                for candidate in masks]
                    totals = {4 * prime - 4 * sum(s.bit_count() - overlap(s, u, prime) for s in supports)
                              for u in range(1, prime)}
                    if totals != {correlation}:
                        raise ValueError("the matched masks failed the direct integer correlation check")
                    return {**report, "status": "PROVED", "signature_comparisons": comparisons,
                            "masks": [candidate << 1 for candidate in masks],
                            "off_zero_autocorrelations": sorted(totals), "shifts_checked": prime - 1}
            signature = ((signature << width) & signature_mask) | (signature >> rotation_tail)

    if report["necklaces_checked"] != expected:
        raise ValueError("the necklace counts differ from the fixed-weight Burnside counts")
    return {**report, "status": "EXCLUDED", "signature_comparisons": comparisons,
            "distinct_left_signatures": len(signatures)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=int, required=True)
    parser.add_argument("--index", type=int, required=True)
    parser.add_argument("--profile", type=int, nargs=4, required=True)
    parser.add_argument("--seconds", type=float, default=600)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if (args.prime < 3 or args.prime % 2 == 0 or prime_power(args.prime) != (args.prime, 1)
            or not 1 <= args.index <= 30 or (args.prime - 1) % args.index
            or any(not 0 <= level <= args.index for level in args.profile)
            or not isfinite(args.seconds) or args.seconds <= 0):
        parser.error("require an odd prime and a valid index up to 30, coset profile and time limit")
    start = monotonic()

    def stop():
        return (monotonic() - start >= args.seconds
                or args.stop_file is not None and args.stop_file.exists())

    record = search(args.prime, args.index, sorted(args.profile), stop)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")
    temporary.replace(args.output)
    print(json.dumps(record))


if __name__ == "__main__":
    main()
