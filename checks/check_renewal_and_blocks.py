"""Check finite instances of Appendix A and Theorem 22.

Enumerate greedy cylinders at renewals and count block types and walks
in small de Bruijn graphs.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import prod

renewal_checks = suffix_checks = 0
for P,Q in [(3,2),(4,3),(5,2),(5,3),(7,4)]:
    q=F(Q,P)
    y=[F(1)]
    d=[]
    for _ in range(26):
        v=y[-1]/q
        d.append(v.numerator//v.denominator)
        y.append(v-d[-1])
    a=1 if d[0]>=2 else next(i+1 for i in range(1,len(d)) if d[i])
    w=a+1
    sites={(0,)*w,(1,)+(0,)*a,(0,1)+(0,)*(a-1)}
    weight=1-F(4,3*(P+Q)**2)
    def paths(n,state=0):
        if not n:
            yield (), (state,)
        else:
            for digit in range(d[state]+1):
                next_state=0 if digit<d[state] else state+1
                for suffix, states in paths(n-1,next_state):
                    yield (digit,)+suffix, (state,)+states
    for t in range(5):
        for prefix, states in paths(t + 3):
            if states[-1]!=0 or any(x==0 for x in states[t:-1]):
                continue
            tau=len(prefix)
            for suffix, suffix_states in paths(3):
                before=q**tau*y[states[-1]]
                after=q**(tau+3)*y[suffix_states[-1]]
                assert after/before==q**3*y[suffix_states[-1]]
                renewal_checks+=1
    for L in range(1,11):
        all_words=list(paths(L))
        size=len(all_words)
        assert size>=q**-L
        starts=list(range(0,L-w+1,w+1))
        def weights(word,states,positions):
            return prod(weight if states[t]==0 and word[t:t+w] in sites else 1 for t in positions)
        for s in range(L+1):
            n=L-s
            kept=[t for t in starts if t+w<=n]
            omitted=set(starts)-set(kept)
            assert all(L-s-w<t<=L-w for t in omitted)
            assert len(omitted)<=(s+w)//(w+1)
            words=[(word,states) for word,states in all_words if states[-1]==s]
            prefixes=[(word,states) for word,states in paths(n) if states[-1]==0]
            assert {word for word,_ in words}=={word+tuple(d[:s]) for word,_ in prefixes}
            left=sum(weights(word,states,kept) for word,states in words)/F(size)
            expect=sum(q**n*weights(word,states,kept) for word,states in prefixes)
            assert left == q**(-n)/size*expect
            assert q**(-n)/size<=q**s
            suffix_checks+=1
print(f'Greedy renewal: {renewal_checks} stopped-cylinder laws and {suffix_checks} suffix transfers checked exactly.')

trail_cases=exchange_cases=0
for Q,r,L in [(2,1,4),(2,2,7),(2,3,11),(3,2,11)]:
    D=range(Q)
    vertices=list(product(D,repeat=r-1))
    edges=list(product(D,repeat=r))
    eid={e:i for i,e in enumerate(edges)}
    def typ(word):
        counts=[0]*len(edges)
        for j in range(len(word)-r+1):
            counts[eid[word[j:j+r]]]+=1
        return tuple(counts)
    def head(v,a):
        return (v+(a,))[1:] if r>1 else ()
    M=Counter(typ(w) for w in product(D,repeat=L))
    for j,num_words in M.items():
        if min(j)<1:
            continue
        diff={v:sum(j[eid[v+(a,)]]-j[eid[(a,)+v]] for a in D) for v in vertices}
        if all(x==0 for x in diff.values()):
            s=t=vertices[0]
        else:
            s=next(v for v,x in diff.items() if x==1)
            t=next(v for v,x in diff.items() if x==-1)
        options=[]
        for v in vertices:
            choices=tuple(a for a in D for _ in range(j[eid[v+(a,)]]))
            row=set(permutations(choices))
            if v!=t:
                # Choose a tree edge that decreases the distance to the root.
                def dist(u):
                    return next(h for h in range(r) if h==r-1 or u[h:]==t[:r-1-h])
                end=next(a for a in D if dist(head(v,a))<dist(v))
                count=j[eid[v+(end,)]]
                before=len(row)
                row={z for z in row if z[-1]==end}
                assert len(row)==before*F(count,len(choices))
            options.append(row)
        assert prod(map(len,options))<=num_words
        for lists in product(*options):
            pending={v:iter(row) for v,row in zip(vertices,lists)}
            v=s
            emitted=[]
            while (a:=next(pending[v],None)) is not None:
                emitted.append(a)
                v=head(v,a)
            assert v==t and typ(s+tuple(emitted))==j
            trail_cases+=1

    root=vertices[0]
    n=max(1,r-1)
    def path_to(v):
        return (0,)*(n-len(v))+v
    U=(0,)+path_to(root)
    V=(1,)+path_to(root)
    def walk(start,digits):
        v=start
        counts=Counter()
        for a in digits:
            counts[v+(a,)]+=1
            v=head(v,a)
        return v,counts
    for s,t in product(vertices,repeat=2):
        a=path_to(root)+U+V+path_to(t)
        b=path_to(root)+V+U+path_to(t)
        assert a!=b and walk(s,a)==walk(s,b) and walk(s,a)[0]==t
        P=Q+1
        label=lambda digits:sum(d*Q**i*P**(len(digits)-1-i) for i,d in enumerate(digits))
        assert label(a)!=label(b)
        exchange_cases+=1
print(f'Block types: {trail_cases} list-generated Euler trails and {exchange_cases} endpoint exchanges checked.')
