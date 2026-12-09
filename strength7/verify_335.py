"""Verify the finite certificate excluding 334 runs, with rational arithmetic.

The accompanying C program exhausts the four-coordinate count vectors and
computes an integer upper bound. This driver produces every lookup-table entry
with upward rounding, enforces the dual signs, and checks the final comparison.
"""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import comb
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

N, E, K, M = 335, 15, 32, 529
DEN = 10**14
TYPES = ('exact','leaves','magnitude')
CLASSES = 17

def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0

def kernel(s,i):
    return Q(sum((-1)**b*choose(i,b)*choose(32-i,s-b) for b in range(s+1)),comb(32,s))

def ceiling(x):
    return -((-x.numerator)//x.denominator)

def load_dual(path):
    cert=json.loads(path.read_text(encoding='utf-8'))
    if cert['target']!=334 or cert['e']!=15 or not isinstance(cert['scale'],int) or cert['scale']<=0:
        raise ValueError('unexpected certificate parameters')
    den=cert['scale']
    p=[Q(int(i==0)) for i in range(33)];q=[Q(0)]*33
    first=[Q(0)]*5;square=[Q(0)]*5;mark=[Q(0)]*5
    constant=Q(0)
    binom=[Q(comb(32,i),2**32) for i in range(33)]
    # Arrays contain the NEGATIVE weighted left-hand side (the residual).
    local=[[[[Q(0) for _ in range(9)] for _ in range(CLASSES)] for _ in range(CLASSES)] for _ in TYPES]
    values=[-13,-9,-5,-1,3,7,11,15,N]
    for key,coef in cert['multipliers']:
        y=Q(coef);kind,*a=key
        if kind in ('lattice','qfloor','pfloor','separate') and y>0:
            raise ValueError('wrong dual sign for a lower bound')
        if kind in ('py','qx'):
            s,=a
            if s not in range(1,5):raise ValueError('invalid Fourier degree')
            if kind=='py':
                for i in range(33):p[i]-=y*N*N*kernel(s,i)
                square[s]+=y
            else:
                for i in range(33):q[i]-=y*N*kernel(s,i)
                first[s]+=y
        elif kind=='lattice':
            s,v=a
            if s not in range(1,33):raise ValueError('invalid lattice degree')
            for i in range(33):
                p[i]-=y*N*N*kernel(s,i)
                q[i]+=2*y*v*N*kernel(s,i)
            distance=min((v-N)%4,(N-v)%4)
            constant+=y*(-v*v+distance**2)
        elif kind in ('qfloor','pfloor'):
            i,=a
            if not 0<=i<=32:raise ValueError('invalid weight')
            if kind=='qfloor':q[i]-=y;rhs=(N-1)*binom[i]/N
            else:p[i]-=y;rhs=(2*(N-1)*binom[i]+int(i==0))/(N*N)
            constant+=y*rhs
        elif kind=='marker':
            j,=a
            if not 0<=j<=4:raise ValueError('invalid marker')
            prob=[Q(choose(i,j)*choose(32-i,4-j),comb(32,4)) for i in range(33)]
            for i in range(33):q[i]+=y*N*prob[i]
            mark[j]-=y
            constant-=y*(N-1)*sum(b*f for b,f in zip(binom,prob))
        elif kind=='separate':
            index,=a
            tag,name,data=cert['local_cuts'][index];t=TYPES.index(tag)
            if name=='rank':
                if len(data)!=CLASSES or not data or any(len(v)!=len(data[0]) for v in data):
                    raise ValueError('inconsistent Gram factor')
                L=[[Q(sum(x*y for x,y in zip(u,v)),den*den) for v in data] for u in data]
                if any(L[j][j]>=N for j in range(CLASSES)):raise ValueError('nonpositive trace')
            else:
                if name=='gram':v=[Q(x,den) for x in data]
                elif name=='frequency':v=[Q(x,den) for x in data[0]];c=Q(data[1],den)
                else:raise ValueError(name)
                if len(v)!=CLASSES:raise ValueError('unexpected class dimension')
            for x,b in product(range(CLASSES),repeat=2):
                for j,h in enumerate(values):
                    if name=='rank':value=(h-L[x][b])**2-(N-L[x][x])*(N-L[b][b])/N
                    elif name=='gram':value=v[x]*v[b]*h
                    elif name=='frequency':value=(v[x]-c)*(v[b]-c)
                    local[t][x][b][j]-=y*value
        else:raise ValueError(f'unrecognized inequality {kind}')
    return constant+max(p)+max(q),first,square,mark,local

def make_tables(file,first,square,mark,local):
    markers=[ceiling(DEN*x) for x in mark]
    vals=[-13,-9,-5,-1,3,7,11,15]
    simple=[ceiling(DEN*(first[j]*v+square[j]*v*v)/comb(4,j)) if j else 0
            for j in range(5) for v in vals]
    entries=[];largest=0
    for diagonal in (False,True):
        for u in range(5):
            factor=Q((1 if diagonal else 2)*comb(32,u),comb(4,u)*M*M)
            for table in local:
                for a in table:
                    for b in a:
                        for value in b:
                            v=ceiling(DEN*factor*value)
                            entries.append(v);largest=max(largest,abs(v))
    # 15 one-character terms and at most 66 unordered local feature pairs
    # each contributing three class kernels, sixteen translations per trial.
    overflow=16*(max(map(abs,markers))+15*max(map(abs,simple))+66*3*largest)
    if overflow>=2**63-1:raise ArithmeticError('integer accumulator would overflow')
    with file.open('wb') as out:
        for seq in (markers,simple,entries):
            out.write(struct.pack('<'+'q'*len(seq),*seq))

def verify(cert,checker):
    const,first,square,mark,local=load_dual(cert)
    with TemporaryDirectory(dir=cert.resolve().parent,prefix='actual-counts-') as work:
        tab=Path(work)/'tables.bin'
        make_tables(tab,first,square,mark,local)
        p=subprocess.run([str(checker.resolve()),tab.name],cwd=work,check=True,capture_output=True,text=True)
    print(p.stdout,end='')
    results=dict(s.split(' ',1) for s in p.stdout.splitlines())
    if int(results['canonical15'])!=444260 or int(results['representatives14'])!=1019660 or int(results['all14'])!=comb(29,14):raise RuntimeError('incomplete count-vector enumeration')
    xmax=Q(int(results['max_units']),16*DEN)
    upper=const+xmax
    print('Dual upper bound for the coincidence probability:',upper)
    print('Necessary lower bound:',Q(1,N))
    if upper>=Q(1,N):raise RuntimeError('certificate does not give a strict contradiction')
    print('PASS: the rational certificate rules out 334 rows and every smaller array.')
    return upper

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('checker',type=Path)
    p.add_argument('--certificate',type=Path,default=Path(__file__).with_name('snapshot-dual-334.json'))
    opt=p.parse_args()
    verify(opt.certificate,opt.checker)

