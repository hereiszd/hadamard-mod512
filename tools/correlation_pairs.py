"""Match four signatures by complementary pair sums on modular coordinates."""

from collections import defaultdict
from itertools import combinations_with_replacement

import numpy as np


def pair_partitions(values, parity):
    groups = defaultdict(list)
    for i, (flag, value) in enumerate(zip(parity, values, strict=True)):
        groups[(int(flag), int(value))].append(i)
    groups = {key: np.array(indices, dtype=np.int64) for key, indices in groups.items()}
    blocks = defaultdict(list)
    counts = defaultdict(int)
    for left_key, right_key in combinations_with_replacement(groups, 2):
        p1, x = left_key
        p2, y = right_key
        bucket = p1 ^ p2, (x + y) % 128
        left, right = groups[left_key], groups[right_key]
        same = left_key == right_key
        blocks[bucket].append((left, right, same))
        counts[bucket] += len(left) * (len(left) + 1) // 2 if same else len(left) * len(right)
    return blocks, counts


def paired_chunks(blocks, encodings, lane_mask):
    index_type = np.uint32 if len(encodings) <= 65_536 else np.uint64
    for left, right, same in blocks:
        for start in range(0, len(left), 96):
            first = left[start : start + 96]
            keys = (encodings[first, None] + encodings[right][None, :]) & lane_mask
            ids = (first[:, None] * len(encodings) + right[None, :]).astype(index_type)
            if same:
                keep = first[:, None] <= right[None, :]
                yield keys[keep], ids[keep]
            else:
                yield keys.ravel(), ids.ravel()


def match_large_rank4(signatures, target, target_parity=0, stop=None):
    """Use packed projections to reject pairs and check full vectors on hits."""
    entries = list(signatures.items())
    values = np.asarray([vec for vec, _ in entries], dtype=np.int16)
    # The sign-word PAF is 1 modulo 4 here. Divide the congruences by four.
    targets = np.broadcast_to(np.asarray(target), (values.shape[1]-1,))
    if np.any(values[:, 1:] % 4 != 1) or np.any(targets % 4):
        raise ValueError("unexpected autocorrelation congruence")
    parity = values[:, 0]
    normalized = (values[:, 1:] - 1) // 4
    targets = ((targets - 4) // 4) % 128
    best = None
    for coordinate in range(normalized.shape[1]):
        if stop is not None and stop():
            return None, {"interrupted": True}
        blocks, counts = pair_partitions(normalized[:, coordinate], parity)
        eligible = sum(
            size for (flag, value), size in counts.items()
            if (flag ^ target_parity, (targets[coordinate] - value) % 128) in counts
        )
        if best is None or eligible < best[0]:
            best = eligible, coordinate, blocks, counts
    eligible, pivot, blocks, counts = best
    projection_columns = []
    columns = sorted(
        (k for k in range(normalized.shape[1]) if k != pivot),
        key=lambda k: -len(np.unique(normalized[:, k])),
    )
    for column in columns:
        if all(not np.array_equal(normalized[:, column], normalized[:, k]) for k in projection_columns):
            projection_columns.append(column)
        if len(projection_columns) == 8:
            break
    encoding = np.zeros(len(entries), dtype=np.uint64)
    for lane, column in enumerate(projection_columns):
        encoding |= normalized[:, column].astype(np.uint64) << (8 * lane)
    lane_mask = np.uint64(sum(127 << (8 * lane) for lane in range(len(projection_columns))))
    target_with_guard = np.uint64(sum(int(128+targets[column]) << (8*lane)
                                      for lane,column in enumerate(projection_columns)))
    visited = set()
    comparisons = 0
    for key in sorted(counts):
        other = key[0] ^ target_parity, (targets[pivot] - key[1]) % 128
        if key in visited or other not in counts:
            continue
        visited.update((key, other))
        if counts[key] > counts[other]:
            key, other = other, key
        keys = np.empty(counts[key], dtype=np.uint64)
        index_type = np.uint32 if len(encoding) <= 65_536 else np.uint64
        pair_ids = np.empty(counts[key], dtype=index_type)
        filled = 0
        for chunk_keys, chunk_ids in paired_chunks(blocks[key], encoding, lane_mask):
            if stop is not None and stop():
                return None, {"interrupted": True}
            end = filled + len(chunk_keys)
            keys[filled:end], pair_ids[filled:end] = chunk_keys, chunk_ids
            filled = end
        if filled != len(keys):
            raise ValueError("unordered pair count disagrees with enumeration")
        order = np.argsort(keys)
        keys, pair_ids = keys[order], pair_ids[order]
        processed = 0
        for chunk_keys, chunk_ids in paired_chunks(blocks[other], encoding, lane_mask):
            if stop is not None and stop():
                return None, {"interrupted": True}
            wanted = (target_with_guard - chunk_keys) & lane_mask
            left = np.searchsorted(keys, wanted)
            right = np.searchsorted(keys, wanted, side="right")
            processed += len(wanted)
            for i in np.flatnonzero(left < right):
                a, b = np.divmod(pair_ids[left[i] : right[i]], len(entries))
                c, d = divmod(int(chunk_ids[i]), len(entries))
                totals = normalized[a] + normalized[b] + normalized[c] + normalized[d]
                matches = np.flatnonzero(np.all(totals % 128 == targets, axis=1))
                comparisons += len(a)
                if len(matches):
                    j = matches[0]
                    return [entries[k][1] for k in (a[j], b[j], c, d)], {
                        "pivot_coordinate": pivot, "projection_columns": projection_columns,
                        "eligible_unordered_pairs": eligible, "full_vector_comparisons": comparisons,
                    }
        if processed != counts[other]:
            raise ValueError("complementary bucket count disagrees with enumeration")
    return None, {
        "pivot_coordinate": pivot, "projection_columns": projection_columns,
        "eligible_unordered_pairs": eligible, "full_vector_comparisons": comparisons,
    }
