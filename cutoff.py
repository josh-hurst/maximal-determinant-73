"""Unrestricted refinement. Integer inequalities for the shape of a putative mu >= 211.

All log gaps are rounded down, the target up, at scale Z. No approximation
is accepted as an inequality without directed integer rounding.
"""
from math import isqrt
from functools import lru_cache
from shape import variance

Z = 10**8
BARBA = 46980


def need(ok,why):
    if not ok:
        raise ArithmeticError(why)


def up(n,d):
    return -((-n)//d)


def log_up(a,b):
    """Upper bound on Z log((b+a)/(b-a)), 0<=a<b. Positive series."""
    need(0<=a<b, "log interval")
    return (up(2*Z*a,b)+up(2*Z*a**3,3*b**3)
            +up(2*Z*a**5,5*b**3*(b*b-a*a)))


def log_down(a,b):
    """Lower bound by the first two positive terms."""
    need(0<=a<b,"log interval")
    return 2*Z*a//b+2*Z*a**3//(3*b**3)


TARGET=log_up(BARBA-211**2,BARBA+211**2)


@lru_cache(None)
def curvature(s,a,D,h):
    """For the lower squared norm L, return lower bounds on Z phi(L), Z L/2."""
    num=2*s*h*h-2*D*h+4*a*a
    den=h*h*324
    need(num>=0,"norm")
    x=isqrt(num*Z*Z//den)
    return x-log_up(x,2*Z+x), num*Z//(2*den)


@lru_cache(None)
def radial(s,k):
    # For any integer u, sum b^2 <= u sum b + k sum (b-u)_+.
    u=min(k,isqrt(2*s))
    extra=max(min(k*j,2*s,s+j*(j-1)//2)-u*j for j in range(74))
    return 2*s*u+k*extra


def gap(s,a,k,n,p):
    """A simultaneous lower bound when n are active and each costs >=p in squared mass."""
    D=min(s+(s*s+a*a)//2, radial(s,k), p*p*n+(k+p)*(2*s-p*n))
    L,H=curvature(s,a,D,145)
    h=1+isqrt((2*s-n+1)*Z*Z)
    T=(min(2*s*h,3*(s+a)*(s-1)*Z//2)
       + up(3*h*D,145)+up(6*max(0,a)*D*Z,145**2)-8*a**3*Z//145**3)
    return 2*a*Z//(18*145)+max(L,H-up(T,3*18**3))


def star(s,a,d,t):
    R,b=s-t,a-d
    Q=BARBA-144*t-36*d+d*d
    need(0<Q<=BARBA,"star")
    m=(1+isqrt(1+4*(t-abs(d))))//2
    lo=18-d-144*min(m,(isqrt(1+4*(t-d))-1)//2)
    hi=18-d+144*min(m,(isqrt(1+4*(t+d))-1)//2)
    mix1=up(Z*((R+b)*max(lo*lo,hi*hi)+(R-b)*max(0,-lo*hi)),2592)
    mix2=up((isqrt(R*Z*Z//2)+1)*(108+12*d+96*t-d*d),6)
    L,_=curvature(R,b,R+(R*R+b*b)//2,144)
    return (log_down(BARBA-Q,BARBA+Q)+2*b*Z//(18*144)
            -up(min(mix1,mix2),Q)+L)


def shapes(target=TARGET, stop=72):
    for W in range(36,stop):
        for s in range((W+2)//3,W+1):
            a=W-2*s
            if (s-a)%2 or W+2*s<91:
                continue
            for k in range(s+1):
                if gap(s,a,k,2,1)>target:
                    continue
                for d in ((k,-k) if k else (0,)):
                    for t in range(k if k else 2, s-abs(a-d)+1,2):
                        if star(s,a,d,t)>target:
                            continue
                        lower=max(2,1+up(k*k,t))
                        for p in (1,2,3):
                            if t<p:
                                continue
                            # p is a lower bound on each active squared row norm.
                            upper=min(73,1+(2*s-t)//p)
                            if upper<lower or gap(s,a,k,lower,p)>target:
                                continue
                            # gap is nondecreasing in n. Search the last feasible n.
                            lo,hi=lower,upper
                            while lo<hi:
                                mid=(lo+hi+1)//2
                                if gap(s,a,k,mid,p)>target:
                                    hi=mid-1
                                else:
                                    lo=mid
                            yield W,s,a,k,t,p,lo


def summarize():
    variance(72,211)
    print("Target (scaled upward)",TARGET)
    out=list(shapes())
    for W in sorted(set(t[0] for t in out)):
        data=[t for t in out if t[0]==W]
        print(W, "S",max(t[1] for t in data),"k",max(t[3] for t in data),
              "rho by p",*(max((t[6] for t in data if t[5]==p),default=0) for p in (1,2,3)),
              "S@37+",max((t[1] for t in data if t[6]>=37),default=0))
    return out

if __name__=="__main__":
    summarize()

