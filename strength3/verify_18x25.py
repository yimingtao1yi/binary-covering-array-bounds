"""Exact, standard-library arithmetic for the proof that CA(18;3,25,2) cannot exist."""

from itertools import combinations_with_replacement
from math import comb


def choose(n, r):
    return comb(n, r) if n >= r else 0


def admissible_tables(w, v):
    """Use oriented sides of size w and v; the lower-right cell is their common complement."""
    for i in range(min(w, v) + 1):
        counts = i, w-i, v-i, 18-w-v+i
        a,b,c,d = counts
        if min(counts)<2:
            continue
        if any(s==2 and min(left,right)<7 for s,left,right in ((a,b,c),(b,a,d),(c,a,d),(d,b,c))):
            continue
        yield counts


def marginal_score(counts, r, j):
    penalty=(2-j)*(1-j)
    return 2*sum(choose(s,r) for s in counts)-penalty*counts.count(r)


def marginal_constant(h, r, j):
    first=h*(choose(8,r)+choose(10,r))+(25-h)*(2*choose(9,r))
    return j*(j+1)*choose(18,r)-2*j*first


def verify():
    cases=[((24,2,12),(25,3,5),(31,3,6)),((17,3,6),)]
    rank_multipliers=[0,5]
    domains=[range(23),range(23,26)]
    expected=[(5200,4672,4672),(1088,952,2380)]
    for terms,rank_weight,domain,max_expect in zip(cases,rank_multipliers,domains,expected):
        group_max=[]
        for w,v in combinations_with_replacement((8,9),2):
            scores=[]
            for counts in admissible_tables(w,v):
                score=sum(weight*marginal_score(counts,r,j) for weight,r,j in terms)
                if w==v==8:
                    score+=rank_weight*34*(counts[0]-4)**2
                scores.append(score)
            group_max.append(max(scores))
        if tuple(group_max)!=max_expect:
            raise ArithmeticError((group_max,max_expect))
        bounds=[]
        for h in domain:
            frequencies=(choose(h,2),h*(25-h),choose(25-h,2))
            bound=sum(m*f for m,f in zip(group_max,frequencies))
            bound+=sum(weight*marginal_constant(h,r,j) for weight,r,j in terms)
            bound-=rank_weight*16*h*(h-17)
            polynomial=(264*h*h-5816*h-336 if not rank_weight else 702*h*h-35326*h+439824)
            if bound!=polynomial or bound>=0:
                raise ArithmeticError((h,bound,polynomial))
            bounds.append(bound)
        print('Short columns',min(domain),'through',max(domain),'; maxima',group_max,'; largest upper bound',max(bounds))
    print('PASS: each of the 26 possible short-column counts is excluded.')


if __name__=='__main__':
    verify()
