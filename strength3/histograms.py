"""Projection histograms under permutations of their coordinate axes."""

from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb


def choose(n, r):
    return comb(n, r) if 0 <= r <= n else 0


def axes(table):
    return tuple(1 << i for i in range(len(table).bit_length() - 1))


@cache
def extract_indices(dim, kept):
    """Group input word indices by their word on the specified, ordered output axes."""
    groups = [[] for _ in range(1 << len(kept))]
    for word in range(1 << dim):
        output = sum((1 << j) for j, bit in enumerate(kept) if word & bit)
        groups[output].append(word)
    return tuple(tuple(g) for g in groups)


@cache
def project(table, kept):
    groups = extract_indices(len(axes(table)), kept)
    return tuple(sum(table[i] for i in group) for group in groups)


@cache
def word_orders(dim):
    bits = tuple(1 << i for i in range(dim))
    return tuple(tuple(g[0] for g in extract_indices(dim, order)) for order in permutations(bits))


@cache
def canonical(table):
    return min(tuple(table[i] for i in order) for order in word_orders(len(axes(table))))


def from_intersections(counts):
    """Boolean lattice Möbius inversion, in order of the individual coordinates."""
    result = list(counts)
    for bit in axes(counts):
        for word in range(len(result)):
            if word & bit == 0:
                result[word] -= result[word | bit]
    return tuple(result)


@cache
def pair_table(key):
    a, b, overlap = key
    return from_intersections((19, a, b, overlap))


def pair_key(table):
    overlap = table[3]
    a, b = sorted((table[1] + overlap, table[2] + overlap))
    return a, b, overlap


def admissible_pair(key):
    table = pair_table(key)
    if min(table) < 2:
        return False
    return all(table[x] != 2 or min(table[x ^ 1], table[x ^ 2]) >= 7 for x in range(4))


def pair_types(weights):
    return [(a, b, i) for a, b in combinations_with_replacement(weights, 2)
            for i in range(min(a, b) + 1) if admissible_pair((a, b, i))]


def triple_types(weights, pairs):
    triples = set()
    overlap_choices = {(a, b): [i for w, v, i in pairs if (w, v) == (a, b)]
                       for a, b in combinations_with_replacement(weights, 2)}
    for a, b, c in combinations_with_replacement(weights, 3):
        for ab, ac, bc in product(overlap_choices[a,b], overlap_choices[a,c], overlap_choices[b,c]):
            for abc in range(min(ab, ac, bc) + 1):
                table = from_intersections((19, a, b, ab, c, ac, bc, abc))
                if min(table) >= 1:
                    triples.add(canonical(table))
    return sorted(triples)


@cache
def four_types():
    """Enumerate all four-column histograms when all four column sums are 9.

    List pair intersections up to permutations, then all triple and four-way
    intersections. Every triple must cover its eight patterns. The four-way
    histogram only has to be nonnegative.
    """
    bits = (1, 2, 4, 8)
    edges = list(combinations(bits, 2))
    triangles = list(combinations(bits, 3))
    edge_orders = []
    for order in permutations(bits):
        rename = dict(zip(bits, order))
        edge_orders.append([edges.index(tuple(sorted((rename[a], rename[b])))) for a,b in edges])

    output = set()
    allowed = [i for i in range(10) if admissible_pair((9, 9, i))]
    for pair_values in product(allowed, repeat=6):
        if any(tuple(pair_values[i] for i in order) < pair_values for order in edge_orders):
            continue
        edges_of = dict(zip(edges, pair_values))
        options = []
        for a, b, c in triangles:
            ab, ac, bc = edges_of[a,b], edges_of[a,c], edges_of[b,c]
            low = max(1, ab + ac - 8, ab + bc - 8, ac + bc - 8)
            high = min(ab - 1, ac - 1, bc - 1, 19 - 27 + ab + ac + bc - 1)
            options.append(range(low, high + 1))
        for triple_values in product(*options):
            intersections = [0] * 16
            intersections[0] = 19
            for a in bits:
                intersections[a] = 9
            for (a,b), val in edges_of.items():
                intersections[a | b] = val
            for triple, val in zip(triangles, triple_values):
                intersections[sum(triple)] = val
            for all_four in range(min(triple_values) + 1):
                intersections[15] = all_four
                table = from_intersections(intersections)
                if min(table) >= 0:
                    output.add(canonical(table))
    return sorted(output)


@cache
def split_cells(table, fixed_arity):
    """For each possible retained set of axes, list the subcell sizes inside each fixed pattern."""
    output = []
    for kept in combinations(axes(table), fixed_arity):
        for group in extract_indices(len(axes(table)), kept):
            output.append(tuple(table[i] for i in group))
    return tuple(output)


@cache
def pointed_three(table):
    """For each fixed one-column side, count the minority support of the other two columns there."""
    result = []
    for a in axes(table):
        b, c = [x for x in axes(table) if x != a]
        for base in (0,a):
            side = [table[base], table[base | b], table[base | c], table[base | b | c]]
            size = sum(side)
            w = side[1] + side[3]
            v = side[2] + side[3]
            flip_b = 2*w > size
            flip_c = 2*v > size
            minority_intersection = side[(0 if flip_b else 1) | (0 if flip_c else 2)]
            result.append((size, min(w,size-w), min(v,size-v), minority_intersection))
    return tuple(result)


@cache
def ordered_anchors(table, number):
    """Expand diagonal or ordered off-diagonal terms for the Gram sum on free columns."""
    bitlist = axes(table)
    result = []
    for order in permutations(bitlist):
        anchors = order[:number]
        free = order[number:]
        if not 1 <= len(free) <= 2:
            raise ValueError("the kernel needs one diagonal column or two ordered free columns")
        groups = extract_indices(len(bitlist), anchors)
        n = tuple(sum(table[z] for z in g) for g in groups)
        w = tuple(sum(table[z] for z in g if z & free[0]) for g in groups)
        if len(free) == 1:
            result.append((n, w, w, w))
        else:
            v = tuple(sum(table[z] for z in g if z & free[1]) for g in groups)
            both = tuple(sum(table[z] for z in g if z & free[0] and z & free[1]) for g in groups)
            result.append((n, w, v, both))
    return tuple(result)


@cache
def kernel(n, degree, w, v, both):
    """Signed matching count by deletion of one of its distinguished edges."""
    if degree == 0:
        return 1
    positive = both * (n - w - v + both)
    negative = (w - both) * (v - both)
    total = 0
    if positive:
        total += positive * kernel(n-2, degree-1, w-1, v-1, both-1)
    if negative:
        total -= negative * kernel(n-2, degree-1, w-1, v-1, both)
    quotient, remainder = divmod(total, degree)
    if remainder:
        raise ArithmeticError("distinguishing an edge multiplies the sum by the degree")
    return quotient
