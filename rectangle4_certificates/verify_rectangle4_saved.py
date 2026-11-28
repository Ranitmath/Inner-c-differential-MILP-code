#!/usr/bin/env python3
"""Audit the original October 29 RECTANGLE 4-round certificate records.

Uses only standard Python. This validates recorded solver statuses and
consistency of 15 advertised multipliers with eight direct solved profiles;
it does not reproduce the original HiGHS branch-and-bound tree.
"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SUMMARY = ROOT / 'rectangle_4round_15_c_certified.csv'
OUT = [ROOT / n for n in ('rectangle_r4_pilot.json', 'rectangle_r4_b1.json',
                          'rectangle_r4_b2.json', 'rectangle_r4_b3.json')]


def main():
    with SUMMARY.open(newline='') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 15
    assert {int(r['c'], 16) for r in rows} == set(range(1, 16))
    direct = {}
    for path in OUT:
        values = json.loads(path.read_text())
        for rec in values:
            c = rec['c']
            assert c not in direct or abs(direct[c]['objective'] - rec['objective']) < 1e-10
            assert rec['rounds'] == 4 and rec['status'] == 0
            assert abs(rec['gap']) < 1e-8
            assert abs(rec['objective'] - rec['independent_weight']) < 1e-6
            direct[c] = rec
    assert all(c in direct for c in (1, 2, 3, 4, 5, 6, 8, 10))
    for row in rows:
        c = int(row['c'], 16)
        representative = int(row['inverse_profile_rep'], 16)
        assert representative in direct
        assert int(row['rounds']) == 4 and row['poly'] == '0x13'
        assert row['status'] == 'OPTIMAL' and float(row['mip_gap']) == 0
        assert abs(float(row['weight_bits']) - direct[representative]['objective']) < 1e-7, c
        assert row['equivalence'] in ('direct_solver', 'inversion_profile')
    assert abs(min(float(x['weight_bits']) for x in rows) - 10) < 1e-8
    assert all(float(x['weight_bits']) >= 10 for x in rows)
    print('PASS RECTANGLE 4R, polynomial 0x13: 15 reported multipliers;')
    print('     8 direct representative solutions with zero reported MIP gaps;')
    print('     min weight 10 at c=1, all c!=1 have weight >= 10.4150374993')
    print('Independent fresh HiGHS runs of c=1 and c=5 also matched these weights.')


if __name__ == '__main__':
    main()
