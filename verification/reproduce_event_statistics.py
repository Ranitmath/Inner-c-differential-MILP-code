#!/usr/bin/env python3
"""Independent, deterministic bootstrap audit of archived keyed-event CSVs.

This is NEW verification code, not the historical bootstrap or original pair
sampler. In particular, the two original SKINNY single-key sampling seeds are
not archived. Uses Python's standard library only; does not alter input files.
"""
import argparse
import csv
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
N_GIFT = 1_000_000
Q = 2**19


def records(path):
    with path.open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def paired_gift():
    groups = []
    files = sorted((ROOT / 'gift_keyed_events').glob('gift64_rounds_*.csv'))
    assert len(files) == 4, f'Expected 4 original GIFT CSVs, found {len(files)}'
    for path in files:
        hits = {}
        for row in records(path):
            if int(row['round']) == 5:
                key = int(row['key_index'])
                condition = int(row['condition'])
                assert int(row['pairs']) == N_GIFT
                assert (key, condition) not in hits
                hits[key, condition] = int(row['matches'])
        assert set(hits) == {(k, c) for k in range(16) for c in (1, 2)}
        groups.extend((hits[k, 1], hits[k, 2]) for k in range(16))
    assert len(groups) == 64
    assert tuple(map(sum, zip(*groups))) == (426, 706)
    return groups


def paired_skinny():
    groups = []
    for batch in 'AB':
        path = ROOT / f'skinny5_single_key/results/skinny5_paired_seed{batch}.csv'
        hits = {}
        for row in records(path):
            if int(row['round']) == 5:
                key = int(row['key_index'])
                mode = row['relation']
                assert int(row['pairs']) == 2_000_000
                assert (key, mode) not in hits
                hits[key, mode] = int(row['full_output_matches'])
        assert set(hits) == {(k, c) for k in range(16)
                             for c in ('xor', 'inner_c4')}
        groups.extend((hits[k, 'xor'], hits[k, 'inner_c4']) for k in range(16))
    assert len(groups) == 32
    assert tuple(map(sum, zip(*groups))) == (550, 329)
    return groups


def one_hit_unbiased(h, n=N_GIFT, q=Q):
    assert 0 <= h <= n and 0 <= q <= n
    if q > n - h:
        return 1.0
    no_hits = math.prod((n - q - j) / (n - j) for j in range(h))
    return 1.0 - no_hits


def percentile(values, probability):
    ordered = sorted(values)
    pos = probability * (len(ordered) - 1)
    lower = int(pos)
    upper = min(lower + 1, len(ordered) - 1)
    return ordered[lower] * (upper - pos) + ordered[upper] * (pos - lower)


def ci(values):
    return percentile(values, .025), percentile(values, .975)


def bootstrap(groups, reps, rng, fun):
    size = len(groups)
    return [fun([groups[rng.randrange(size)] for _ in range(size)])
            for _ in range(reps)]


def ratio(rows):
    first = sum(x[0] for x in rows)
    second = sum(x[1] for x in rows)
    return second / first if first else math.nan


def mean_column(rows, index):
    return sum(x[index] for x in rows) / len(rows)


def invert_mean_onehit(groups, condition, target):
    # Exact finite-sample integer-Q inversion of the sample-mean U_Q curve.
    lo, hi = 0, N_GIFT
    while lo < hi:
        mid = (lo + hi) // 2
        estimate = sum(one_hit_unbiased(row[condition], q=mid)
                       for row in groups) / len(groups)
        if estimate >= target:
            hi = mid
        else:
            lo = mid + 1
    return lo


def output(label, vals, digits=4):
    low, high = ci(vals)
    print(f'  {label}: 95% percentile CI [{low:.{digits}f}, {high:.{digits}f}]')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replicates', type=int, default=20_000)
    parser.add_argument('--seed', type=int, default=20261128)
    args = parser.parse_args()
    assert args.replicates >= 100
    rng = random.Random(args.seed)
    gift = paired_gift()
    skinny = paired_skinny()
    gift_onehit = [(one_hit_unbiased(x), one_hit_unbiased(y)) for x, y in gift]
    assert abs(mean_column(gift_onehit, 0) - .9671069290680399) < 1e-10
    assert abs(mean_column(gift_onehit, 1) - .9970585309142496) < 1e-10
    print(f'Independent bootstrap audit; replicates={args.replicates}; seed={args.seed}')
    print('Seed is NEW bootstrap seed, NOT either lost SKINNY experiment seed.')
    print('GIFT-64 5R: XOR 426, inner-c 706 (64 keys x 1M trials/condition)')
    print(f'  inner/XOR observed ratio: {ratio(gift):.6f}')
    output('inner/XOR key bootstrap', bootstrap(gift, args.replicates, rng, ratio))
    print(f'  U_Q XOR: {mean_column(gift_onehit, 0):.10f}')
    print(f'  U_Q inner-c: {mean_column(gift_onehit, 1):.10f}')
    for label, fun in [
        ('U_Q XOR', lambda x: mean_column(x, 0)),
        ('U_Q inner-c', lambda x: mean_column(x, 1)),
        ('U_Q (inner-c minus XOR)',
         lambda x: mean_column(x, 1) - mean_column(x, 0)),
    ]:
        output(label, bootstrap(gift_onehit, args.replicates, rng, fun))
    print('  Inverted mean U_Q thresholds (XOR Q, inner-c Q):')
    for target, expected in [(0.90, (349024, 207205)),
                             (0.95, (457436, 269901)),
                             (0.99, (714200, 416378))]:
        values = (invert_mean_onehit(gift, 0, target),
                  invert_mean_onehit(gift, 1, target))
        assert values == expected, (target, values, expected)
        print(f'    {target:.0%}: {values[0]:,}, {values[1]:,}')
    print('SKINNY-64 single-key 5R: XOR 550, inner-c 329 (32 keys x 2M trials/condition)')
    print(f'  XOR/inner observed ratio: {1 / ratio(skinny):.6f}')
    output('XOR/inner key bootstrap', bootstrap(
        skinny, args.replicates, rng,
        lambda x: sum(t[0] for t in x) / sum(t[1] for t in x)))
    print('PASS keyed-event totals and reproducible independent bootstrap analysis')


if __name__ == '__main__':
    main()
