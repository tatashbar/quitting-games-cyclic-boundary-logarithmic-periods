"""The four-player centre game (Remark 6.2, Proposition 6.1, Theorem 1(b)).

Normalized rewards: own solo 0, adverse solo -1, favourable solo 25/6, designated
pair 1/4 (argument win), other quitter -1, a player who continues while two or more
quit 3/50, perpetual continuation -1. Block survival 1/5. For N = 1, 3, 8, 15 the profile
of Proposition 6.1 has 4(N+1) rows and regret exactly 4^-(N+1) at every phase; with
designated reward 0 the four-row cycle has regret 0 at every phase. The asserts at the
top check constants of Lemma 4.8 (box, contraction bound < 1/3), 35/33 and
L(1/5 + 1/25) = 1. Regret: for each phase and player, the best of the quit dates in one
period and never quitting (later dates scale the gain over never quitting by the
opponents' survival over a period). Exact arithmetic; standard library only.
"""
from fractions import Fraction as F

L=F(25,6)
eta=F(1,50)
lo,hi=F(3,31),F(12,31)
assert F(49,50)/(F(49,50)+L+eta)>lo
assert F(51,50)/(F(51,50)+(L-eta)*(1-hi))<hi
assert F(51,50)*(2*L*hi+2*eta/(1-hi))/(F(49,50)+(L-eta)*(1-hi))**2<F(1,3)
assert F(7,6)/F(11,10)==F(35,33)
assert L*(F(1,5)+F(1,25))==1

def reward(n,i,S,win):
    if not S: return F(-1)
    if len(S)==1:
        j=next(iter(S))
        return F(0) if j==i else F(-1) if j==(i+1)%n else L
    if i not in S: return F(3,50)
    if len(S)==2 and (i+1)%n in S: return win
    return F(-1)

def calendar(n,N):
    rows=[]
    for j in range(n):
        c=F(0)
        while c<F(4,5):
            cp=min(F(4,5),4*c if c else F(1,4**N))
            rows.append((j,(cp-c)/(1-c)))
            c=cp
    return rows

def value_of(n,i,rows,win,opponents_only):
    total=F(0)
    carry=F(1)
    for j,p in rows:
        if opponents_only and j==i: continue
        total += carry*p*reward(n,i,{j},win)
        carry *= 1-p
    assert carry < 1
    return total/(1-carry)

def regret(rows,win,n=4):
    best=F(0)
    for phase in range(len(rows)):
        cycle=rows[phase:]+rows[:phase]
        for i in range(n):
            U=value_of(n,i,cycle,win,False)
            V=value_of(n,i,cycle,win,True)
            carry=F(1)
            cumulative=F(0)
            for j,p in cycle:
                if j==i:
                    Q=F(0)
                else:
                    Q=p*reward(n,i,{i,j},win)
                V=max(V,cumulative+carry*Q)
                if j!=i:
                    cumulative+=carry*p*reward(n,i,{j},win)
                    carry*=1-p
            best=max(best,V-U)
    return best

for N in (1,3,8,15):
    rows=calendar(4,N)
    z=regret(rows,F(1,4))
    assert z==F(1,4**(N+1)) and len(rows)==4*(N+1)
    print(f'N={N}: {len(rows)} rows, all-phase regret {z}')
assert regret([(j,F(4,5)) for j in range(4)],F(0))==0
print('Zero winning-edge boundary: exact four-row cycle.')
