"""Check finite phase and digit identities used by Lemma 14 and Theorem 1.

Enumerate signs, shifted phases and conditional digit laws, including
negative frequencies and composite denominators.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

rng=Random(641503)
bases=[(3,2),(4,3),(5,4),(7,6),(11,8),(25,9)]
digit_cases=lift_cases=phase_cases=sign_cases=0

def phase(P,Q,k,f,j):
    modulus=Q**j
    x=f*pow(P,-(k+1-j),modulus)%modulus
    return F(x-modulus if 2*x>=modulus else x,modulus)

def phase_vector(P,Q,k,f):
    return [phase(P,Q,k,f,j) for j in range(1,k+1)]

def digit(x,q,Q):
    return x//Q**q%Q

for P,Q in bases:
    for k in range(5,14):
        for _ in range(16):
            f=rng.randrange(-Q**(k-3),Q**(k-3))
            s=rng.randrange(min(k,4))
            g=f
            if g==0:
                g=1
            while g%Q==0:
                g//=Q
            aligned=phase_vector(P,Q,k,Q**s*g)
            assert aligned==[F(0)]*s+phase_vector(P,Q,k-s,g)
            lift_cases+=1
            w=rng.randrange(1,5)
            u=rng.randrange(w+1)
            M=P**(w-u)*Q**u
            a=phase_vector(P,Q,k+w,M*f)
            assert a[:u]==[F(0)]*u
            assert a[u:u+k]==phase_vector(P,Q,k,f)
            for j,r in enumerate(a[u+k:],1):
                assert (r-F(P**(j-1)*f,Q**(k+j))).denominator==1
            phase_cases+=1
            vals=[rng.randrange(-Q**3,Q**3) for _ in range(3)]
            shifts=[rng.randrange(w+1) for _ in vals]
            parts=[P**(w-ui)*Q**ui*zi for ui,zi in zip(shifts,vals)]
            shifted_energy=sum(x*x for z in parts for x in phase_vector(P,Q,k+w,z))
            sign_avg=sum(
                sum(x*x for x in phase_vector(P,Q,k+w,sum(c*z for c,z in zip(cs,parts))))
                for cs in product([-1,1],repeat=3)
            )/8
            assert sign_avg<=shifted_energy
            sign_cases+=1

    for _ in range(42):
        d,w,t=3,3,3
        M=Q**d
        support=rng.sample(range(-(M//2)+1,M//2),min(3,M-2))
        masses=[rng.randrange(1,20) for _ in support]
        all_inputs=list(product(zip(support,masses),repeat=t))
        shifts=[rng.randrange(w+1) for _ in range(t)]
        multipliers=[rng.choice([-1,1])*P**(w-ui) for ui in shifts]
        for q in range(w+d):
            fixed=defaultdict(list)
            for row in all_inputs:
                values, ps=zip(*row)
                prefix=tuple(
                    z if q-ui>=d else z%Q**max(0,q-ui)
                    for z,ui in zip(values,shifts)
                )
                digits=tuple(digit(z,q-ui,Q) if 0<=q-ui<d else 0 for z,ui in zip(values,shifts))
                output=sum(mult*Q**ui*z for mult,ui,z in zip(multipliers,shifts,values))
                carry=sum(mult*Q**ui*p for mult,ui,p in zip(multipliers,shifts,prefix))
                assert (output-carry)%Q**q==0
                assert digit(output,q,Q)==(carry//Q**q+sum(mult*Di for mult,Di in zip(multipliers,digits)))%Q
                fixed[prefix].append((digits,prod(ps),digit(output,q,Q)))
            for group in fixed.values():
                N=sum(count for _,count,_ in group)
                marginal=[Counter() for _ in range(t)]
                joint=Counter()
                for xs,count,Y in group:
                    joint[xs]+=count
                    for j,x in enumerate(xs):
                        marginal[j][x]+=count
                for xs in product(*marginal):
                    assert joint[xs]*N**(t-1)==prod(marginal[i][x] for i,x in enumerate(xs))
                mode=[max(row,key=row.get) for row in marginal]
                p=[F(N-row[x],N) for row,x in zip(marginal,mode)]
                U=sum(p)
                events=[i for i,pi in enumerate(p) if pi and U-pi<=F(1,2*Q)]
                if events:
                    r=F(sum(count for xs,count,_ in group if sum(mult*(x-x0) for mult,x,x0 in zip(multipliers,xs,mode))%Q),N)
                    assert U<=1-F(1,2*Q) and U/(2*Q)<=r<=U
                digit_cases+=1

print(f'Passed {phase_cases} exact shifted-phase checks, {sign_cases} sign-averaging checks, and {digit_cases} conditional digit laws.')
print(f'Passed {lift_cases} exact energy-lift identities for the nonzero band reduction.')
