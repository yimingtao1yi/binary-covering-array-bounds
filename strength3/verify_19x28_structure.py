"""Check the two integer inequalities for a hypothetical 19-row binary CA on 28 columns."""

from itertools import combinations_with_replacement
from math import comb


def tables(w, v):
    for i in range(min(w,v)+1):
        a,b,c,d=i,w-i,v-i,19-w-v+i
        if min(a,b,c,d)<2:
            continue
        if any(s==2 and (left<7 or right<7) for s,left,right in ((a,b,c),(b,a,d),(c,a,d),(d,b,c))):
            continue
        yield a,b,c,d


def verify():
    formulas=[(range(8,16),[(18,2,13),(35,3,6),(5,3,7)],218,0,(5164,4372,4372)),
              (range(16,29),[(7,2,13)],690,1,(546,518,1488))]
    for interval,terms,short,mixed,expected in formulas:
        maxima=[]
        for w,v in combinations_with_replacement((8,9),2):
            scores=[]
            for cells in tables(w,v):
                i=cells[0]
                value=sum(y*(2*sum(comb(c,r) for c in cells)-(2-j)*(1-j)*cells.count(r)) for y,r,j in terms)
                value-=short*(int(w==8)+int(v==8))*(i!=4)
                q=13 if w==v==9 else 12
                value+=mixed*36*(1+(w==8))*(1+(v==8))*(3*i-q)**2
                scores.append(value)
            maxima.append(max(scores))
        if tuple(maxima)!=expected:raise ArithmeticError(maxima)
        bounds=[]
        for h in interval:
            b=28-h
            upper=sum(i*j for i,j in zip(maxima,(comb(h,2),h*b,comb(b,2))))+2*h*short
            for y,r,j in terms:
                first=h*(comb(8,r)+comb(11,r))+b*(comb(9,r)+comb(10,r))
                upper+=y*(j*(j+1)*comb(19,r)-2*j*first)
            upper+=mixed*(18*(576*h+196*b)-(24*h+14*b)**2)
            polynomial=396*h*h-9226*h+48258 if not mixed else 399*h*h-26673*h+312662
            if upper!=polynomial or upper>=0:raise ArithmeticError((h,upper,polynomial))
            bounds.append(upper)
        print(min(interval),'through',max(interval),'; maxima',maxima,'; largest bound',max(bounds))
    print('PASS: a hypothetical CA(19;3,28,2) has no more than seven 8|11 columns.')


if __name__=='__main__':
    verify()
