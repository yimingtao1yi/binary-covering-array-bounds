"""Finite arithmetic for the constraints on a hypothetical CA(18;3,28,2)."""

from itertools import combinations
from math import comb
from fractions import Fraction


def lower_shadow(q, uniformity):
    """Kruskal-Katona minimum lower-shadow cardinality of q k-sets."""
    size = 0
    k = uniformity
    while q:
        n = k
        while comb(n + 1, k) <= q:
            n += 1
        size += comb(n, k - 1)
        q -= comb(n, k)
        k -= 1
    return size


def check():
    # Colex order realizes the Kruskal-Katona minimum. Compute the same
    # shadows independently on an actual family of 5-subsets of [8].
    colex = sorted(sum(1 << i for i in x) for x in combinations(range(8), 5))
    for q in range(1, 28):
        explicit = {x ^ (1 << i) for x in colex[:q] for i in range(8) if x >> i & 1}
        bound = lower_shadow(q, 5)
        if len(explicit) != bound or (q >= 3 and bound < q + 9):
            raise ValueError((q, len(explicit), bound))
        print(f'{q:2d} three-element small sides: forbidden balanced cuts >= {bound:2d}; columns <= {q + 35 - bound:2d}')
    print('Every eight-row slice with 27 columns has at most two 3|5 cuts.')
    # h short columns, b balanced columns, and Gram matrices on dimension 17.
    feasible = []
    for h in range(18):
        b = 28 - h
        trace_lower = 18 * b - 2 * h
        squared_trace_upper = (17 - h) * (18**2*b + 6**2*b*(b-1))
        if trace_lower**2 <= squared_trace_upper:
            feasible.append(h)
    if feasible != list(range(12)):
        raise ValueError(feasible)
    print(f'After excluding every two-cell of size 2, the Schur bound gives h in {feasible}.')
    M = 1 + 32 + comb(32, 2) + comb(31, 2)
    for n,rank,diagonal in [(302,302,302),(303,304,302)]:
        bound = Fraction(diagonal**2*(M-rank),rank*(M-1))
        if not bound > 14**2:
            raise ValueError((n,bound))
        print(f'At N={n}, assuming every five-cell has at least 9 rows gives 196 >= {bound}, impossible.')


if __name__ == '__main__':
    check()
