"""Exact local integer inequalities for the proof W >= 36 at order 73.

Enumerate multiplicities of a single row's nonzero defect entries, never
matrices or graphs. Standard library, no floating point or external input.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt

def need(ok, message):
    if not ok:
        raise ArithmeticError(message)

def cost(a):
    return a*(2*a+1)

# A single row uses at most 35 units. At -5 and 4 the cost already exceeds 35.
VALUES = tuple(a for a in range(-4,4) if a)

def profiles(i=0, e=0, r=0, h=0, d=0, m=0):
    """Cost, signed sum, squared norm, support size, largest absolute entry."""
    if i==len(VALUES):
        yield e,r,h,d,m
        return
    a=VALUES[i]
    for t in range(1+(35-e)//cost(a)):
        yield from profiles(i+1, e+t*cost(a),r+t*a,h+t*a*a,d+t,max(m,abs(a) if t else 0))

PROFILES=sorted(set(profiles()))

def possible(q,x,signs):
    # q is a lower bound on the number of isolated columns.
    c=len(signs)
    N=73-c
    t=x-sum(signs)
    # Free-coordinate variance times q*N.
    V=N*(72+q-c*q)-q*t*t
    if V<0:
        return
    for e,r,h,d,m in PROFILES:
        if d==1:
            continue  # it would force a free coordinate to be constant
        if d==2 and (h!=2*m*m or 2*q-73>15):
            continue  # equal absolute coefficients, proportional on q columns
        # Cauchy bounds the absolute integer response by sqrt(h*(1+72/q-c)).
        cap=isqrt(h*(72+q-c*q)//q)
        for y in range(-cap,cap+1):
            if (y-r)%2 or (d==2 and y):
                continue
            if q*(N*y-t*r)**2>V*(N*h-r*r):
                continue
            yield e,r,h,d,y

def check_local(q,x,signs,offset,ratio,center_max):
    sg=1 if x<13 else -1
    c=len(signs)
    def score(y):
        return sg*(x*y+2*y*y)
    best=F(0)
    center=0
    for e,r,h,d,y in possible(q,x,signs):
        for fixed in product((0,)+VALUES,repeat=c):
            f=sum(cost(a) for a in fixed)
            if e+f>35:
                continue
            D=y+sum(a*s for a,s in zip(fixed,signs))
            # A fixed row has a zero diagonal, so one fixed coefficient is zero.
            if c and 0 in fixed:
                center=max(center,score(D))
                need(score(D)<=center_max,(q,x,signs,e,r,h,d,y,fixed,"fixed"))
            if e+f==0:
                continue
            charge=e+2*f
            need(charge>=offset and score(D)<=ratio*(charge-offset),
                 (q,x,signs,e,r,h,d,y,fixed,charge,score(D)))
            if charge>offset:
                best=max(best,F(score(D),charge-offset))
    print(f"x={x}, q>={q}, fixed={signs}, offset={offset}, max ratio={best}, max fixed score={center}")

def test():
    # Lower bounds on q, both sides.
    q=3
    for _ in range(3):
        q=73-35-(1+72//q)
    need(q==35,"bootstrap")
    need(4*35*F(3,8)*(1+F(72,35))**2<24**2,"x too small")
    need(1+F(72,35)<F(15**2,73),"x too large")
    for x,cap in [(9,2),(11,1),(13,0)]:
        # Given q>=35, both sides have <=2 fixed, hence q>=36.
        need(3+F((x-3)**2,70)>1+F(72,35),"three fixed")
        if x>=11:
            need(2+F((x-2)**2,71)>1+F(72,36),"two fixed")
        if x==13:
            need(1+F(12**2,72)>1+F(72,37),"one fixed")
    need(2+F(9**2,71)>1+F(72,36),"mixed signs")
    need(1+F(12**2,72)>1+F(72,37),"one negative")
    for signs,bound in [((),F(13,2)),((-1,),F(11,2)),((1,),F(11,2)),((1,1),F(3))]:
        check_local(36,9,signs,0,bound,68)
        need(70*bound+len(signs)*68<549,"x=9")
    check_local(46,11,(1,),0,F(13,6),30)
    check_local(37,11,(1,),2,F(13,3),51)
    need(70*F(13,6)+30<184 and (70-54)*F(13,3)+51<184,"one fixed")
    for x,target in [(11,184),(13,208)]:
        check_local(52,x,(),0,F(13,5),0)
        check_local(38,x,(),2,F(13),0)
        need(70*F(13,5)<target and (70-56)*13<target,"outside middle interval")
        # For 22..27 active vertices, q>=46, so all active costs are >=3.
        need(all(e==0 or e>=3 for e,*_ in possible(46,x,())),"minimum cost 3")
        for e,r,h,d,y in possible(50,x,()):
            if not 1<=e<=7:
                continue
            need(3<=e and r*r<=9+10*(e-3),"degree moment")
            if x==11:
                need(r<=e-6 and y*y<=1+3*(e-3),"11 middle")
            if x==13:
                need(y in (-1,0),"13 middle")
    # At 22 or 23 vertices the Cauchy error simplifies as below.
    for x,err in [(11,14),(13,F(11,2))]:
        need(238*(1+F(72,50)-F(x*x,73))<err*err,"aggregate error")
    need(11*(14-F(62*11,73))+2*34<184,"11 middle total")
    need(11*(F(70*13,73)+F(11,2))<208,"13 middle total")
    print("All necessary local inequalities passed. W <= 35 is excluded by the proof.")

if __name__=="__main__":
    test()

