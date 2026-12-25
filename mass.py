"""Exact local inequalities for max(4S+a, 4S_B+b) >= 91 given W >= 36.

No optimizer, search over signs, or floating point. See the accompanying paper.
"""
from math import isqrt
from fractions import Fraction as F
from itertools import product


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def cost(u):
    return u*(4*u+1)


LIMIT = 90
VALUES = tuple(a for a in range(-4, 5) if a)
SCALE = 73*100


def profiles(i=0, e=0, r=0, d=0, m=0):
    if i == len(VALUES):
        yield e, r, d, m
        return
    a = VALUES[i]
    for n in range((LIMIT-e)//cost(a)+1):
        yield from profiles(i+1, e+n*cost(a), r+n*a, d+n,
                            max(m, abs(a) if n else 0))


PROFILES = sorted(set(profiles()))


def multipliers(x, rho, c):
    # Return gamma and 100 times ell. Used only when there are no fixed rows.
    if x != 11 or c:
        return 0, 0
    if rho == 9:
        return 6, 20
    if 10 <= rho <= 11:
        return 8, 23
    if 12 <= rho <= 13:
        return 10, 30
    if 14 <= rho <= 16:
        return 8, 40
    return 0, 0


def points(x, rho, signs):
    c = len(signs)
    z = x-sum(signs)
    N = 73-c
    q = 73-rho
    V = N*(72+(1-c)*q)-q*z*z
    if V < 0:
        return None
    fixed = [(sum(map(cost, coeff)), sum(a*b for a,b in zip(coeff,signs)),
              0 in coeff) for coeff in product((0,)+VALUES, repeat=c)]
    gamma, ell100 = multipliers(x, rho, c)
    sg = 1 if x < 13 else -1
    scores = {}
    center = 0
    for e,r,d,m in PROFILES:
        h = (e-r)//4
        if d == 1 or d > rho-1:
            continue
        if d == 2 and (2*q-73 > 17 or h != 2*m*m):
            continue
        cap = isqrt((72+(1-c)*q)*h//q)
        for y in range(-cap+(cap-r)%2, cap+1, 2):
            if d == 2 and y:
                continue
            if q*(N*y-z*r)**2 > V*(N*h-r*r):
                continue
            for f,extra,can_be_center in fixed:
                if e+f > LIMIT:
                    continue
                D = y+extra
                score = sg*(x*D+2*D*D)
                if can_be_center:
                    center = max(center, score)
                if e+f == 0:
                    continue
                charge = e+2*f
                val = (score-gamma*D)*SCALE+100*gamma*x*r+73*ell100*r*r
                if charge not in scores or val > scores[charge]:
                    scores[charge] = val
    base = F(c*center)
    if ell100:
        base += F(25*gamma**2, ell100)*(1+F(72,q)-F(x*x,73))
    return base, scores


def envelope(scores, R):
    """Maximum of the linear objective with R rows and total charge <= 180."""
    if R == 0:
        return F(0)
    low = [(u,v) for u,v in scores.items() if R*u <= 180]
    high = [(u,v) for u,v in scores.items() if R*u > 180]
    if not low:
        return None
    num = max(R*v for _,v in low)
    den = 1
    for u,v in low:
        for w,y in high:
            p = (R*w-180)*v + (180-R*u)*y
            if p*den > num*(w-u):
                num,den = p,w-u
    return F(num, den*SCALE)


def test():
    check(73-60 == 13 and 73-30-(1+72//13) == 37
          and 73-30-(1+72//37) == 41, "bootstrap")
    check(60*(1+F(72,41))**2 < 24**2 and 1+F(72,41) < F(225,73), "x")
    for x in (9,11,13):
        target = 566 if x == 9 else 201
        for signs in ((),(1,),(-1,),(1,1),(1,-1),(-1,-1)):
            c = len(signs)
            cases = []
            for rho in range(2,31+c):
                res = points(x,rho,signs)
                if res is None:
                    continue
                base, scores = res
                for R in range(max(0,rho-c),rho+1):
                    value = envelope(scores,R)
                    if value is None:
                        continue
                    bound = base+value
                    check(bound < target, (x, signs, rho, R, bound, target))
                    cases.append((bound, rho, R))
            if cases:
                bound, rho, R = max(cases)
                print(f"x={x}, fixed={signs}, maximum bound {bound} < {target}"
                      f" (rho={rho}, R={R})")
    print("The local score inequalities for K <= 90 on both sides passed.")


if __name__ == "__main__":
    test()

