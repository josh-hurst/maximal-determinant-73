"""Rational, upward/downward rounded determinants from the accompanying paper."""
from math import isqrt
from fractions import Fraction as F

BARBA = 46980
GOAL = 212
ROOT_DEN = 1000000
# log(z) <= (z-1/z)/2 for z >= 1
TARGET = (F(BARBA, GOAL**2)-F(GOAL**2, BARBA))/2


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def root_upper(z):
    return F(1+isqrt(z.numerator*ROOT_DEN**2//z.denominator), ROOT_DEN)


def variance(W, upper):
    C = 73*72
    z = F(isqrt((C+16*W)*ROOT_DEN**2//C),ROOT_DEN)
    check(324*(73+72*z)*((73-z)/72)**72 < upper**2, (W,upper))
    print(f"Trace and variance at W >= {W} give mu < {upper}.")


def second(s,a,D,h):
    return (2*s-F(2*D,h)+F(4*a*a,h*h))/324


def phi(L):
    check(L >= 0,L)
    return L/(2+F(4,3)*root_upper(L))


def degree_bound(s,a):
    return s+(s*s+a*a)//2


def global_gap(s,a,k):
    D = min(degree_bound(s,a), 2*s*k)
    L = second(s,a,D,145)
    return F(2*a,18*145)+phi(L)


def star_gap(s,a,d,t):
    r,b = s-t,a-d
    Q = BARBA-144*t-36*d+d*d
    check(0 < Q <= BARBA, Q)
    u = F(1,2)-F(d,36)
    m = (1+isqrt(1+4*(t-abs(d))))//2
    pos = min(m,(isqrt(1+4*(t+d))-1)//2)
    neg = min(m,(isqrt(1+4*(t-d))-1)//2)
    lo,hi = u-4*neg,u+4*pos
    mix = F(r+b,2)*max(lo*lo,hi*hi)+F(r-b,2)*max(0,-lo*hi)
    mix = min(mix,root_upper(F(r,2))*(18+2*d+16*t-F(d*d,6)))
    L = second(r,b,degree_bound(r,b),144)
    return F(2*(BARBA-Q),BARBA+Q)+F(2*b,18*144)-mix/Q+phi(L)


def test():
    variance(36,214)
    variance(60,212)
    counts=[0,0]
    weakest = (F(1),None)
    for W in range(36,60):
        for s in range((W+2)//3,W+1):
            a=W-2*s
            if (s-a)%2 or W+2*s<91:
                continue
            for k in range(s+1):
                g=global_gap(s,a,k)
                if g>TARGET:
                    counts[0]+=1
                    continue
                for d in ((k,-k) if k else (0,)):
                    for t in range(k,s-abs(a-d)+1,2):
                        val=max(g,star_gap(s,a,d,t))
                        counts[1]+=1
                        if val<weakest[0]:
                            weakest=val,(W,s,a,d,t)
    g,who=weakest
    print(f"Global cutoffs {counts[0]}, residual star checks {counts[1]}.")
    print(f"Smallest residual gap bound {g} at {who}. Required > {TARGET}.")
    check(g>TARGET, "gap")
    print(f"Combined inequalities give mu < {GOAL}.")


if __name__ == "__main__":
    test()

