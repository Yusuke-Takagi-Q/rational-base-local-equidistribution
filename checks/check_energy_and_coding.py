"""Check finite instances of Lemmas 12 and 15 with exact arithmetic.

Check modular phase runs and the local product, then encode and decode
synthetic weighted words with single and nested recording intervals.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import reduce
from math import gcd, prod
from random import Random

def val(x,p):
    count=0
    while x%p==0:
        x//=p
        count+=1
    return count

def primes(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%d for d in range(2,int(p**0.5)+1))]

rng=Random(810734)
base_count=0
for P,Q in [(3,2),(4,3),(5,4),(7,6),(8,3),(11,4),(25,6)]:
    for _ in range(250):
        h=24
        u=rng.randrange(-Q**h,Q**h)
        if u%Q==0:
            continue
        A=[0]+[(u*pow(P,-(h+1-j),Q**j)+Q**j//2)%Q**j-Q**j//2 for j in range(1,h+1)]
        assert all(A[1:])
        runs=[]
        for j in range(1,h):
            if A[j+1]==P*A[j]:
                if runs and runs[-1][1]==j:
                    runs[-1]=(runs[-1][0],j+1)
                else:
                    runs.append((j,j+1))
        if len(runs)<2:
            continue
        if rng.randrange(2):
            runs=runs[::2]
        if len(runs)<2:
            continue
        a,b=zip(*runs)
        s=len(runs)
        z=[A[j] for j in a]
        C=[]
        for i in range(s-1):
            diff=z[i+1]-P**(a[i+1]-a[i])*z[i]
            assert diff%Q**b[i]==0
            c=diff//Q**b[i]
            assert 0<abs(c)<=2*P**(a[i+1]-b[i])
            C.append(c)
        W=[P**(a[-1]-a[0])*z[0]]+[P**(a[-1]-a[i+1])*Q**b[i]*C[i] for i in range(s-1)]
        partials=[sum(W[:i+1]) for i in range(s)]
        assert partials==[P**(a[-1]-a[i])*z[i] for i in range(s)]
        pp=primes(P*Q)
        actual=F(prod(abs(x) for x in partials),prod(p**sum(val(w,p) for w in W) for p in pp))
        formula=F(prod(map(abs,z)),Q**sum(b[:-1])*prod(p**sum(val(w,p) for w in [z[0],*C]) for p in pp))
        assert actual==formula
        assert actual<=F(Q**b[-1],2**s*P**sum(y-x for x,y in runs))
        g=reduce(gcd,W)
        assert reduce(gcd,partials)==g
        assert all((W[i]//g)!=0 for i in range(s))
        assert all(F(abs(w),g)<=2*max(abs(x//g) for x in partials) for w in W)
        base_count+=1
print(f'Lemma 12: {base_count} exact phase-run, local-product and primitive-height checks.')

Q,R0,depth=2,4,60
R1=R0**8
k=R1**2
small,large=F(1,2*R0**4),F(1,R1**4)

def law(target, choices):
    ans={}
    mass=F(1)
    for j,p in choices.items():
        alt=target[:j]+(1-target[j],)+target[j+1:]
        ans[alt]=mass*(1-p)
        mass*=p
    ans[target]=mass
    return ans

def key(j,p,mode,a):
    if mode==a or not F(1,k*k)<=p<=F(1,R0**4):
        return None
    R=R0
    while p*(R**8)**4<=1:
        R=R**8
    for g in range(3):
        offset=g*(R-1)//3
        start=j-(j-offset)%R
        if j-start<R//2:
            return g,R,start
    raise AssertionError('no interval')

def supply(words):
    pm=defaultdict(lambda: [F(0),F(0)])
    for z,p in words.items():
        for j,a in enumerate(z):
            pm[z[:j]][a]+=p
    def conditional(prefix):
        row=pm[prefix]
        vals=[x/sum(row) for x in row]
        return vals, max(range(Q),key=vals.__getitem__)
    return conditional

def assigned(word,cond):
    I=defaultdict(list)
    for j,a in enumerate(word):
        p,mode=cond(word[:j])
        ident=key(j,p[a],mode,a)
        if ident is not None:
            I[ident].append((j,a))
    return I

def encode(word,groups):
    by_pos={j:ident for ident, pairs in groups.items() for j,_ in pairs}
    code=[]
    for j,a in enumerate(word):
        ident=by_pos.get(j)
        if ident is None:
            code.append(a)
        elif groups[ident][0][0]==j:
            code.extend([a,*groups[ident][1:],'stop'])
    return tuple(code)

def decode(code,cond):
    seq=iter(code)
    prefix=()
    opened=set()
    pending={}
    weight=F(1)
    for j in range(depth):
        p,mode=cond(prefix)
        if j in pending:
            a,ident=pending.pop(j)
            assert key(j,p[a],mode,a)==ident
            prefix+=(a,)
            continue
        a=next(seq)
        ident=key(j,p[a],mode,a)
        allowed=[b for b in range(Q) if p[b] and key(j,p[b],mode,b) not in opened]
        assert a in allowed
        weight*=p[a]/sum(p[b] for b in allowed)
        prefix+=(a,)
        if ident is None:
            continue
        assert ident not in opened
        opened.add(ident)
        _,R,start=ident
        last=j
        while True:
            item=next(seq)
            weight/=Q*R+1
            if item=='stop':
                break
            pos,digit=item
            assert last<pos<depth and start<=pos<start+R and pos not in pending
            last=pos
            pending[pos]=(digit,ident)
    assert not pending and next(seq,None) is None
    return prefix,weight

n_words=lists=nested=0
for sample in range(120):
    target=tuple(rng.randrange(Q) for j in range(depth))
    positions=sorted(set(rng.sample(range(depth),25)+[0,1,2,3,depth-1]))
    choices={j:(large if rng.randrange(4)==0 else small) for j in positions}
    words=law(target,choices)
    cond=supply(words)
    bank={}
    for word in words:
        groups=assigned(word,cond)
        code=encode(word,groups)
        dec,weight=decode(code,cond)
        assert dec==word and code not in bank
        bank[code]=weight
        coverage=defaultdict(list)
        for I,pairs in groups.items():
            g,R,start=I
            assert start<=pairs[0][0]<start+R//2
            rare=prod(cond(word[:j])[0][a] for j,a in pairs)
            assert F(1,(Q*R+1)**(2*len(pairs)))>=rare
            lists+=len(pairs)>1
            subs=[J for J in groups if J[0]==g and J[1]<R and start<=J[2]<start+R]
            nested+=bool(subs)
            kept=[(pairs[0][0]+1,pairs[0][0]+R//2+1)]
            for _,w,x in subs:
                remaining=[]
                for lo,hi in kept:
                    if x>=hi or x+w<=lo:
                        remaining.append((lo,hi))
                    else:
                        if lo<x:
                            remaining.append((lo,x))
                        if x+w<hi:
                            remaining.append((x+w,hi))
                kept=remaining
            coverage[g].extend(kept)
        for intervals in coverage.values():
            intervals.sort()
            assert all(end<=start for (_,end),(start,_) in zip(intervals,intervals[1:]))
        n_words+=1
    assert sum(bank.values())<=1
    for code in bank:
        assert all(code[:j] not in bank for j in range(len(code)))
assert lists and nested
print(f'Lemma 15: {n_words} exact round trips, {lists} nontrivial lists, {nested} active intervals with nested descendants.')
