"""Reconstruct both bounds for CAN(3,28,2) using only standard-library arithmetic."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
from inequalities import verify_branch
from verify_18x25 import verify as check18
from verify_19x28_structure import verify as check19
from verify_slice import lower_shadow

ROOT=Path(__file__).resolve().parent


def verify_upper():
    rows=[tuple(map(int,line.split())) for line in (ROOT/"CA_20_3_28_2.txt").read_text().splitlines()]
    if len(rows)!=20 or any(len(row)!=28 or set(row)-{0,1} for row in rows):
        raise ValueError("malformed upper-bound array")
    for triple in combinations(range(28),3):
        if len({tuple(row[j] for j in triple) for row in rows})!=8:
            raise ValueError(("uncovered triple",triple))
    print("PASS: all 3,276 triples contain all eight patterns in the independently sourced 20-row array.")


def main():
    for m in range(3,28):
        if lower_shadow(m,5)<m+9:
            raise ArithmeticError("eight-row shadow bound")
    check18()
    check19()
    for h in range(8):
        proof=json.loads((ROOT/"certificates"/f"h{h}.json").read_text())
        verify_branch(h,proof)
    verify_upper()
    print("PASS: CAN(3,28,2) = 20.")


if __name__=="__main__":
    main()
