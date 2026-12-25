"""Final local certificate for the unrestricted order-73 bound mu < 211.

This extends the smaller inequalities of isolation.py and mass.py.
Read the accompanying paper for the reductions.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from cutoff import need, summarize

VALUES=tuple(i for i in range(-5,5) if i)
SCALE=7300


def charge(a):
    return a*(2*a+1)


def row_profiles(i=0,e=0,r=0,d=0,m=0):
    if i==len(VALUES):
        yield e,r,d,m
        return
    a=VALUES[i]
    for j in range((49-e)//charge(a)+1):
        yield from row_profiles(i+1,e+j*charge(a),r+j*a,d+j,max(m,abs(a) if j else 0))


ROWS=sorted(set(row_profiles()))


def free(q,x,signs,w,rho):
    c=len(signs)
    N=73-c
    z=x-sum(signs)
    V=(72+q-c*q)*N-q*z*z
    if V<0:
        return
    for e,r,d,m in ROWS:
        if e>w:
            break
        h=(e-r)//2
        if d==1 or d>rho-1 or (d==2 and (2*q-73>19 or h!=2*m*m)):
            continue
        L=isqrt((72+q-c*q)*h//q)
        for y in range(-L+(L-r)%2,L+1,2):
            if d==2 and y:
                continue
            if q*(N*y-z*r)**2<=V*(N*h-r*r):
                yield e,r,y


def profile(q,x,signs,w,rho,g=0,l=0):
    """Return upper scores at each active charge, and maximum fixed score."""
    sg=1 if x<13 else -1
    if signs:
        need((g,l)==(0,0),"free multiplier used for fixed sign")
    extras=sorted(set((sum(map(charge,f)),sum(a*b for a,b in zip(f,signs)),0 in f)
                       for f in product((0,)+VALUES,repeat=len(signs))))
    data={}
    center=0
    for e,r,y in free(q,x,signs,w,rho):
        for f,value,center_possible in extras:
            if e+f>w:
                break
            D=y+value
            score=sg*(x*D+2*D*D)
            if center_possible:
                center=max(center,score)
            if e+f:
                cost=e+2*f
                val=(score-g*D)*SCALE+100*g*x*r+73*l*r*r
                if cost not in data or val>data[cost]:
                    data[cost]=val
    return data,center


def average(data,n,budget):
    # Enumerate every extreme solution with one or two charge levels.
    if n==0:
        return F(0)
    under=[(a,u) for a,u in data.items() if a*n<=budget]
    over=[(a,u) for a,u in data.items() if a*n>budget]
    if not under:
        return None
    num=max(n*u for a,u in under)
    den=1
    for a,u in under:
        for b,v in over:
            z=(b*n-budget)*u+(budget-a*n)*v
            if z*den>num*(b-a):
                num=z
                den=b-a
    return F(num,den*SCALE)


def Wcap(rho):
    for upto,maxw in ((24,49),(27,46),(31,45),(33,44),(35,43),(38,42)):
        if rho<=upto:
            return maxw
    raise ArithmeticError("rho")


def verify_shape():
    high=summarize()
    for W in range(36,72):
        # K <= 90 cases need only the support and squared-mass tests.
        low=[(W,s,W-2*s,s,s,p,2*s//p)
             for s in range((W+2)//3,W+1) if W+2*s<=90 and (W-s)%2==0
             for p in (1,2,3)]
        status=[t for t in high if t[0]==W]
        if not status:
            continue  # at least one side has K>=91
        need(W<=49,("W",W))
        for _,s,a,k,t,p,n in status+low:
            need(n<=54 and s<=39 and a>=-35,"support or mass")
            need(W<=46 or a>=0,"large W sign")
            if p==1:
                need(n<37 or s<=36,"37 case")
                if n>=37 and s>=36:
                    need(W==42 and k<=16,"exceptional fixed case")
                # Once c<=3 on both sides, rho<=s+3.
                need(W<43 or min(s+3,n)<=35,"q >= 38")
                need(W<46 or min(s+3,n)<=27,"q >= 46")
                # Once c<=2 on both sides the charge limits follow.
                need(W<=Wcap(min(s+2,n,38)), "piecewise budget")
            if p==2:
                need(n<=30 and (n<=26 or W<=40),("minimum 2",W,s,n))
            if p==3:
                need(n<=20 and (n<=16 or W<=46),("minimum 3",W,s,n))
    # Refined bootstrap after the two shape alternatives are combined.
    need(73-54==19 and 1+72//19==4 and 73-39-4==30 and 1+72//30==3,
         "first fixed counts")
    need(73-36-3==34, "second support")
    need(4*F(13*42,36)*(1+F(72,34))**2<30**2,"x up to five")
    need(3+F(4*4,70)>1+F(72,34),"at most two fixed")
    for w,q in ((42,35),(45,38),(49,46)):
        need(4*F(13*w,36)*(1+F(72,q))**2<24**2,"x up to seven")
        need(1+F(72,q)<F(225,73),"x from fifteen")
    need(2+F(9*9,71)>1+F(72,35),"mixed pair or x>=11 pair")
    need(1+F(12*12,72)>1+F(72,37),"x11 negative or x13 positive")
    need(1+F(14*14,72)>1+F(72,36),"x13 negative")
    need(min(charge(a) for a in VALUES if abs(1+4*a)>=13)==21,"two-neighbour cost")
    need(2*27+2*(21-1)>2*40,"exclusion")


def simple():
    # Uniform bounds. A larger rho parameter here relaxes the neighbour count.
    for sig,slope in [((),F(13,3)),((1,),F(11,3)),((1,1),F(3))]:
        q=53 if not sig else 35
        data,center=profile(q,9,sig,49,73)
        need(all(v<=SCALE*slope*m for m,v in data.items()),("slope",sig))
        need(98*slope+len(sig)*center<549,("score",sig,center))
        print("x=9, fixed",sig,"score <=",98*slope+len(sig)*center,"< 549")


def fixed():
    for x,sig,target,top in ((9,(-1,),549,38),(11,(1,),184,37)):
        vals=[]
        for rho in range(2,top+1):
            w=Wcap(rho)
            data,center=profile(73-rho,x,sig,w,rho)
            for n in [rho-1,rho]:
                b=average(data,n,2*w)
                if b is None:
                    continue
                need(b+center<target,(x,sig,rho,w,n,b,center))
                vals.append((b+center,rho))
        print("x=",x,"fixed",sig,"max bound",max(vals,default="no feasible active count"),"<",target)


def multipliers(x,n):
    if x!=11:
        return 0,0
    if n in (6,10,11,12,17):
        return 7,20
    if n==7:
        return 4,10
    if n in (8,9):
        return 8,23
    if n in (13,14,15):
        return 6,15
    if n in (16,18,19,20):
        return 7,15
    return 0,0


def no_fixed():
    for x in (11,13):
        for w,maxrho in ((46,20),(49,16)):
            target=203 if x==13 else (184 if w==46 else 219)
            vals=[]
            for n in range(2,maxrho+1):
                g,l=multipliers(x,n)
                data,_=profile(73-n,x,(),w,n,g,l)
                b=average(data,n,2*w)
                if b is None:
                    continue
                if l:
                    b+=F(25*g*g,l)*(1+F(72,73-n)-F(x*x,73))
                need(b<target,(x,w,n,g,l,b,target))
                vals.append((b,n))
            print("x=",x,"empty fixed, W range",("36..46" if w==46 else "47..49"),
                  "max bound",max(vals,default="no feasible active count"),"<",target)


if __name__=="__main__":
    verify_shape()
    simple()
    fixed()
    no_fixed()
    print("All supplemental inequalities for mu < 211 passed.")

