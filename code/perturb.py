"""Exact finite-order stationary perturbation in an open finite TASEP segment."""
from fractions import Fraction as F
from itertools import combinations


def coefficients(radius, kill, degree_limit=2):
    n=2*radius+1
    states=[s for k in range(degree_limit+1) for s in combinations(range(n),k)]
    # With injection off, jumps only move right or reduce particle count.
    order=sorted((s for s in states if s), key=lambda s:(-len(s),sum(s),s))
    p0={():F(1)}
    coeffs=[p0]
    for degree in range(1,degree_limit+1):
        rhs={s:F(0) for s in states}
        for s,mass in coeffs[-1].items():
            if not mass: continue
            # Q1 is the coefficient of alpha: injection increases, exit decreases.
            if 0 not in s:
                rhs[(0,)+s]+=mass
                rhs[s]-=mass
            if n-1 in s:
                rhs[s[:-1]]-=mass
                rhs[s]+=mass
        current={}
        for s in order:
            moves=[]
            for j,x in enumerate(s):
                if x==n-1:
                    moves.append((s[:-1],F(1)))
                elif x+1 not in s:
                    moves.append((s[:j]+(x+1,)+s[j+1:],F(1)))
                if x==radius:
                    moves.append((s[:j]+s[j+1:],kill))
            current[s]=rhs[s]/sum(rate for dest,rate in moves)
            for dest,rate in moves:
                rhs[dest]+=rate*current[s]
        assert rhs[()]==0
        current[()]=-sum(current.values())
        coeffs.append(current)
    return coeffs


if __name__=="__main__":
    for radius in (2,3,7,12):
        for kill in (F(1,3),F(1),F(4)):
            p=coefficients(radius,kill)
            b=sum(v for s,v in p[2].items() if radius in s and radius+1 in s)
            flux2=sum(v for s,v in p[2].items() if radius in s and radius+1 not in s)
            prediction=(2+kill)/(2*(1+kill)**3)
            assert b==prediction
            assert flux2==-(1+kill*b)/(1+kill)
            print(f"L={radius} kappa={kill} pair_coeff={b} outgoing_quadratic={flux2}")
