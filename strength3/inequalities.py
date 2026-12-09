"""Rebuild an exact dual contradiction from named combinatorial inequalities.

This checker uses the mathematical type as each variable's key. It does not
import the search implementation and does not use a matrix of supplied
coefficients. Every row is re-derived from the possible projections.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod

from histograms import (axes, canonical, choose, four_types, kernel, ordered_anchors,
                        pair_key, pair_table, pair_types, pointed_three, project,
                        split_cells, triple_types)

ROWS = 19
COLS = 28
CAP = {2: 24, 3: 16, 4: 14, 5: 12, 6: 12, 7: 28, 8: 28, 9: 28, 10: 28}


@cache
def choose_cells(table, r, ones):
    return sum(choose(n, r) for word,n in enumerate(table)
               if ones is None or word.bit_count() == ones)


@cache
def support_sizes(table):
    return tuple(project(table,(bit,))[1] for bit in axes(table))


@cache
def subsets_in_fixed_cell(table, r, s):
    return sum(choose(x, r) for block in split_cells(table, 2)
               if sum(block) == s for x in block)


@cache
def short_anchored(table, r):
    counts = 0
    for bit in axes(table):
        if project(table,(bit,))[1] == 8:
            counts += sum(choose(n, r) for word,n in enumerate(table) if word & bit)
    return counts


@cache
def projection_counts(table, arity):
    result = Counter()
    for bits in combinations(axes(table), arity):
        small = project(table,bits)
        result[pair_key(small) if arity == 2 else canonical(small)] += 1
    return result


def short_constant_range(r):
    balanced = choose(8-r,4-r)
    lower = 1 + max(0, 25 - (35 - balanced))
    upper = 1 if r >= 6 else 1 + balanced + 2
    return range(lower, min(upper,CAP[r]) + 1)


def trace_score(table, side, parameters):
    shifts = {w: F(a,b) for w,a,b in parameters}
    result = F(0)
    for n, w, v, i in pointed_three(table):
        if n != side:
            continue
        first = w - F(w*w,n) - shifts[w]**2
        second = v - F(v*v,n) - shifts[v]**2
        inner = i - F(w*v,n) - shifts[w]*shifts[v]
        if min(first, second) < 0:
            raise ValueError("the positive-inertia trace inequality needs a nonnegative trace")
        result += 2*((n-1)*inner**2 - first*second) + F(n-2,COLS-2)*(first**2 + second**2)
    return result


class Branch:
    def __init__(self, h):
        self.h = h
        self.weights = {9: COLS-h}
        if h:
            self.weights[8] = h
        weights = sorted(self.weights)
        self.pairs = pair_types(weights)
        self.tables = {
            "P": {p:pair_table(p) for p in self.pairs},
            "T": {t:t for t in triple_types(weights, self.pairs)},
            "Q": {q:q for q in four_types()} if h == 0 else {},
        }
        self.rows = {r:range(cap+1) for r,cap in CAP.items()}
        self.oriented = {r:[(j,g) for j in ([COLS] if r == 1 else self.rows[r])
                            for g in range(j+1)] for r in range(1,7)}
        self.row_triples = {}
        for t in combinations_with_replacement(self.rows[2],3):
            numerator = sum(t)-COLS
            if numerator >= 0 and numerator % 2 == 0:
                common = numerator // 2
                if common <= min(t[0],CAP[3]):
                    self.row_triples[t] = common
        sizes = sorted({s for tab in self.tables["P"].values() for s in tab})
        self.cell_flags = {
            (r,s):range(2,3 if r == s else CAP[r]+1)
            for r in self.rows for s in sizes if r <= s
        }
        self.short_flags = {r:short_constant_range(r) for r in range(2,9)} if h else {}
        self.coefficient = defaultdict(F)
        self.lower = F(0)

    def check_row(self, tag):
        """Return the valid interval of the linear form and its sparse coefficients."""
        name, *params = tag
        d = {}
        lo = hi = 0
        if name == "pair-mass":
            a,b = params
            lo = hi = choose(self.weights[a],2) if a == b else self.weights[a]*self.weights[b]
            d = {("P",p):1 for p in self.pairs if p[:2] == (a,b)}
        elif name == "extend-pair":
            p = tuple(params)
            d = {("T",t):projection_counts(t,2)[p] for t in self.tables["T"]}
            d["P",p] = -(COLS-2)
        elif name == "extend-triple":
            t = tuple(params[0])
            d = {("Q",q):projection_counts(q,3)[t] for q in self.tables["Q"]}
            d["T",t] = -(COLS-3)
        elif name == "oriented-forget":
            r,j = params
            d = {("O",r,j,g):1 for g in range(j+1)}
            d["R",r,j] = -1
        elif name == "single-row-mass":
            d = {("O",1,COLS,g):1 for g in range(COLS+1)}
            lo = hi = ROWS
        elif name == "oriented-moment":
            r,arity,ones = params
            d = {("O",r,j,g):choose(g,ones)*choose(j-g,arity-ones) for j,g in self.oriented[r]}
            if arity == 1:
                lo = hi = sum(number*choose(w if ones else ROWS-w,r) for w,number in self.weights.items())
            else:
                kind = {2:"P",3:"T",4:"Q"}[arity]
                d.update({(kind,z):-choose_cells(t,r,ones) for z,t in self.tables[kind].items()})
        elif name in ("exact-cell","oriented-exact-cell"):
            r = params[0]
            ones = None if name == "exact-cell" else params[1]
            key = ("R",r,2) if ones is None else ("O",r,2,ones)
            d[key] = 1
            for p,t in self.tables["P"].items():
                d["P",p] = -sum(x == r for word,x in enumerate(t) if ones is None or word.bit_count() == ones)
            hi = None
        elif name == "global-trace":
            a,shift = params
            if shift*ROWS < a*a or shift >= a:
                raise ValueError("inadmissible trace shift")
            h = self.weights[a]
            d = {("P",p):2*(ROWS-1)*(p[2]-shift)**2 for p in self.pairs if p[:2] == (a,a)}
            lo = (h*h - (ROWS-1)*h)*(a-shift)**2
            hi = None
        elif name == "short-exceptions":
            d = {("P",p):p[:2].count(8)*int(p[2] != 4) for p in self.pairs}
            hi = 2*self.h
        elif name == "slice-trace":
            side, u = params
            d = {("T",t):trace_score(t,side,u) for t in self.tables["T"]}
            hi = None
        elif name == "row-triple-pair":
            j, = params
            d = {("U",t):t.count(j) for t in self.row_triples}
            d["R",2,j] = -(ROWS-2)
        elif name == "row-triple-collapse":
            j, = params
            d = {("U",t):int(common == j) for t,common in self.row_triples.items()}
            d["R",3,j] = -1
        elif name == "characters":
            degree, = params
            lo, hi = -ROWS, None
            for j in self.rows[2]:
                inner = sum((-1)**i*choose(COLS-j,i)*choose(j,degree-i) for i in range(degree+1))
                d["R",2,j] = F(2*inner,choose(COLS,degree))
        elif name.startswith("row-moment-"):
            r, = params
            degree = int(name[-1])
            d = {("R",r,j):choose(j,degree) for j in self.rows[r]}
            if degree == 0:
                lo = hi = choose(ROWS,r)
            elif degree == 1:
                lo = hi = sum(m*(choose(w,r)+choose(ROWS-w,r)) for w,m in self.weights.items())
            else:
                kind = {2:"P",3:"T"}[degree]
                d.update({(kind,z):-choose_cells(t,r,None) for z,t in self.tables[kind].items()})
        elif name == "cell-flag-forget":
            r,j = params
            d = {("Z",r,j,s):1 for (r0,s),allowed in self.cell_flags.items() if r0 == r and j in allowed}
            d["R",r,j] = -choose(j,2)
        elif name.startswith("cell-flag-moment-"):
            r,s = params
            degree = int(name[-1])
            d = {("Z",r,j,s):choose(j-2,degree) for j in self.cell_flags[r,s]}
            kind = {0:"P",1:"T",2:"Q"}[degree]
            d.update({(kind,z):-subsets_in_fixed_cell(t,r,s) for z,t in self.tables[kind].items()})
        elif name == "cell-flag-drop":
            r,s,cutoff = params
            lo, hi = None, 0
            d = {("Z",r,j,s):r for j in self.cell_flags[r,s] if j >= cutoff}
            d.update({("Z",r-1,j,s):-(s-r+1) for j in self.cell_flags[r-1,s] if j >= cutoff})
        elif name.startswith("short-flag-moment-"):
            r, = params
            degree = int(name[-1])
            d = {("B",r,j):choose(j-1,degree) for j in self.short_flags[r]}
            if degree == 0:
                lo = hi = self.h*choose(8,r)
            else:
                kind = {1:"P",2:"T"}[degree]
                d.update({(kind,z):-short_anchored(t,r) for z,t in self.tables[kind].items()})
        elif name == "short-flag-forget":
            r,j = params
            d = {("B",r,j):1, ("R",r,j):-min(j,self.h)}
            lo, hi = None, 0
        else:
            raise ValueError(f"unknown or unused inequality {name}")
        return lo, hi, d

    def base(self, tag, weight):
        lo, hi, d = self.check_row(tag)
        rhs = lo if weight > 0 else hi
        if rhs is None:
            raise ValueError(f"wrong sign multiplying one-sided inequality {tag}")
        self.lower += weight*rhs
        for key, value in d.items():
            if value:
                self.coefficient[key] += weight*value

    def gram(self, descriptor, multiplier):
        if multiplier < 0:
            raise ValueError("Gram multipliers must be nonnegative")
        tag = descriptor[0]
        if tag == "three":
            _,anchor,left,right,classes,weights = descriptor
            # Gram degrees are supplied in order (inside the 1-side, outside).
            target = (ROWS-anchor,anchor)
            degrees = (right,left)
            anchors = 1
            diagonal_kind, off_kind = "P","T"
            class_of = lambda w: (sum(w),w[1])
        elif tag == "four":
            _,target,degrees,classes,weights = descriptor
            target, degrees = tuple(target), tuple(degrees)
            anchors = 2
            diagonal_kind, off_kind = "T","Q"
            class_of = tuple
        else:
            raise ValueError("unrecognized Gram descriptor")
        if len(target) != len(degrees) or sum(target) != ROWS:
            raise ValueError("wrong anchor dimensions")
        if any(type(v) is not int or not 0 <= v <= n//2 for n,v in zip(target,degrees)):
            raise ValueError("invalid matching degree")
        if len(classes) != len(weights) or any(type(v) is not int for v in weights):
            raise ValueError("the Gram witness uses integer class weights")
        W = dict(zip(map(tuple, classes),weights))
        for kind in (diagonal_kind,off_kind):
            for key,table in self.tables[kind].items():
                total = 0
                for sizes, u, v, both in ordered_anchors(table,anchors):
                    if sizes != target:
                        continue
                    factor = W.get(class_of(u),0) * W.get(class_of(v),0)
                    if factor:
                        total += factor*prod(kernel(n,e,b,c,x) for n,e,b,c,x in zip(sizes,degrees,u,v,both))
                if total:
                    self.coefficient[kind,key] += multiplier*total

    def residual_upper(self):
        c = self.coefficient.copy()
        # Fold each row-subset flag into the number of containing cells.
        for (r,s), js in self.cell_flags.items():
            best = max(c.pop(("Z",r,j,s),0) for j in js)
            if best:
                for p,table in self.tables["P"].items():
                    c["P",p] += best * choose(s,r) * table.count(s)
        # Fold oriented row counts into ordinary row counts.
        for r in self.oriented:
            if r > 1:
                for j in self.rows[r]:
                    c["R",r,j] += max(c.pop(("O",r,j,g),0) for g in range(j+1))
        groups = defaultdict(list)
        mass = {}
        def include(group,key,total):
            groups[group].append(c.pop(key,0))
            mass[group] = total
        for p in self.pairs:
            a,b,x = p
            total = choose(self.weights[a],2) if a == b else self.weights[a]*self.weights[b]
            include(("P",a,b),("P",p),total)
        for t in self.tables["T"]:
            short = support_sizes(t).count(8)
            include(("T",short),("T",t),choose(self.h,short)*choose(COLS-self.h,3-short))
        for q in self.tables["Q"]:
            include(("Q",),("Q",q),choose(COLS,4))
        for r,js in self.rows.items():
            for j in js:
                include(("R",r),("R",r,j),choose(ROWS,r))
        for t in self.row_triples:
            include(("U",),("U",t),choose(ROWS,3))
        for j,g in self.oriented[1]:
            include(("O",1),("O",1,j,g),ROWS)
        for r,js in self.short_flags.items():
            for j in js:
                include(("B",r),("B",r,j),self.h*choose(8,r))
        if any(c.values()):
            raise ValueError("unbounded coefficient on an unknown type")
        return sum(mass[g]*max(values) for g,values in groups.items())


def rational(a,b):
    if type(a) is not int or type(b) is not int or b <= 0:
        raise ValueError("the multiplier is not given as a rational number")
    return F(a,b)


def verify_branch(h, data):
    if data["h"] != h or not 0 <= h <= 7:
        raise ValueError("wrong short-column branch")
    branch = Branch(h)
    for name, a, b in data["base"]:
        weight = rational(a,b)
        if weight:
            branch.base(name,weight)
    for descriptor, a, b in data["gram"]:
        branch.gram(descriptor, rational(a,b) / (2**48)**2)
    computed = branch.lower-branch.residual_upper()
    expected = F(data["expected_margin"])
    if computed != expected or computed <= 0:
        raise ArithmeticError(f"branch {h}: obtained {computed}, expected {expected}")
    print(f"h={h}: {len(data['base'])} base, {len(data['gram'])} Gram, exact gap {computed}.", flush=True)
    return computed
