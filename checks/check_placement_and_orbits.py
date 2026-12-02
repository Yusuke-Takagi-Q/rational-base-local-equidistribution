"""Check finite instances of Proposition 29 and Theorems 24 and 31.

Search for placement witnesses, compare both rational saving bounds,
verify residue classes of small automata and check shifted ceiling orbits.
"""

from fractions import Fraction as F
from math import gcd, isqrt, lcm, prod
from random import Random
rng=Random(29102431)

def ceil(x):
    return -(-x.numerator//x.denominator)

placement=bad_pairs=0
for P,Q,B in [(3,2,F(3,4)),(4,3,F(3963,5000)),(5,4,F(9,10)),(7,4,F(4,5))]:
    assert P**B.numerator>Q**B.denominator
    for d in range(1,5):
        h=ceil(B*d)+2
        E=Q**d
        for start in range(max(1,d+1-h),15):
            end=max(start+h,(start+B*d)//(1-B)+1)
            K=end+2
            def witness(u):
                v=u+h
                modulus=Q**v
                p=P**(K+1-u)
                inv=pow(p,-1,modulus)
                for e in range(-E,E+1):
                    if not e: continue
                    residue=e*inv%modulus
                    b=residue if 2*residue<modulus else residue-modulus
                    U=p*b
                    if 0<abs(U)<P**(K+1-v)*modulus:
                        return U,e
            tests=[witness(u) for u in range(start,end-h+1)]
            assert None in tests
            for left,right in zip(tests,tests[1:]):
                if left is not None and right is not None:
                    assert left[0]*right[1]==right[0]*left[1]
                    bad_pairs+=1
            placement+=1
# Independent rational exponent calculation from the printed parameters.
B=F('0.7926')
theta=(1-B)**24/(3-B+3*(1-B)/B)
eta=theta/(1-theta)
assert eta<F(1,10**16)
assert eta*(1-F('0.63093')-B*F('0.4338'))>F('3.38e-19')>F('3.3e-19')
assert F('0.0281')*(1-F('0.63093')-F('0.8')*F('0.096'))==F('0.008212787')
print(f'Proposition 29: {placement} small placement searches and {bad_pairs} adjacent bad pairs, plus both exact exponents.')

def closure(edges):
    reach=[]
    for root in range(len(edges)):
        seen={root}
        todo=[root]
        while todo:
            for v in edges[todo.pop()]:
                if v>=0 and v not in seen:
                    seen.add(v)
                    todo.append(v)
        reach.append(seen)
    return reach

count=0
for sample in range(800):
    n=rng.randrange(1,7)
    edges=[(rng.randrange(-1,n),rng.randrange(-1,n)) for _ in range(n)]
    finals=set(rng.sample(range(n),rng.randrange(1,n+1)))
    reach=closure(edges)
    comps={frozenset(v for v in reach[u] if u in reach[v]) for u in range(n)}
    branch=set()
    m=1
    for comp in comps:
        root=min(comp)
        depths={root:0}
        q=[root]
        for u in q:
            for v in edges[u]:
                if v in comp and v not in depths:
                    depths[v]=depths[u]+1
                    q.append(v)
        period=0
        for u in comp:
            heads=[v for v in edges[u] if v in comp]
            for v in heads:
                period=gcd(period,depths[u]+1-depths[v])
            if len(heads)>1:
                branch |= comp
        if period:
            m=lcm(m,period)
    # Independent reachability on a lift whose state records the residue and the branch flag.
    for modulus in {m,2*m}:
        tasks=[(0,0,0 in branch)]
        reached=set(tasks)
        for u,r,b in tasks:
            for v in edges[u]:
                if v<0: continue
                nxt=(v,(r+1)%modulus,b or v in branch)
                if nxt not in reached:
                    reached.add(nxt)
                    tasks.append(nxt)
        productive={r for u,r,b in reached if b and u in finals}
        # Iterate exact accepted length sets to the first repeated lifted state.
        X={(0,0 in branch)}
        seen={}
        values=[]
        k=0
        while (state:=(k%modulus,frozenset(X))) not in seen:
            seen[state]=k
            values.append(any(b and u in finals for u,b in X))
            X={(v,b or v in branch) for u,b in X for v in edges[u] if v>=0}
            k+=1
        assert productive=={j%modulus for j,v in enumerate(values) if v}
        assert all(values[j]==(j%modulus in productive) for j in range(seen[state],k))
        count+=1
print(f'Theorem 24: {count} exact finite-automaton residue and refinement checks.')

def supported_norm(n,primes):
    for p in primes:
        while n%p==0:
            n//=p
    return n
def primes(n):
    return [i for i in range(2,n+1) if n%i==0 and all(i%d for d in range(2,isqrt(i)+1))]
counts=0
for P,Q in [(3,2),(4,3),(5,4),(7,4),(7,6),(25,9)]:
    pp,pq=primes(P),primes(Q)
    for m in [1,2,3,17,97]:
        N=190
        orbit=[m]
        digit=[]
        for _ in range(N):
            orbit.append((P*orbit[-1]+Q-1)//Q)
            digit.append(Q*orbit[-1]-P*orbit[-2])
        for h in range(1,isqrt(N)+1):
            B=[y-x for x,y in zip(orbit,orbit[h:])]
            e=[y-x for x,y in zip(digit,digit[h:])]
            assert all(B[t]>0 and Q*B[t+1]==P*B[t]+e[t] for t in range(N-h))
            seed=[rng.randrange(Q) for _ in range(h)]
            assert sum(x!=0 for x in e)<=2*sum(x!=seed[t%h] for t,x in enumerate(digit))
            a,b=19,45
            runs=[]
            for t in range(a,b):
                if e[t]==0: continue
                if runs and t-runs[-1][-1]<2:
                    runs[-1].append(t)
                else:
                    runs.append([t])
            C=[sum(e[t]*Q**(t-group[0])*P**(group[-1]-t) for t in group) for group in runs]
            assert all(c%Q for c in C)
            W=[P**(b-a)*B[a]]+[Q**(group[0]-a)*P**(b-1-group[-1])*c for c,group in zip(C,runs)]
            assert sum(W)==Q**(b-a)*B[b]
            def smooth(x,ps):
                return x//supported_norm(x,ps)
            absW=[abs(x) for x in W]
            num=prod(absW)
            den=prod(smooth(w,pp) for w in absW)*prod(smooth(w,pq) for w in [sum(W),*absW[1:]])
            assert F(num,den)<=F(B[a]*prod(map(abs,C)),Q**(b-a))
            counts+=1
print(f'Theorem 31: {counts} exact orbit, local-product and Hamming checks.')
