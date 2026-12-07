"""Compare a finite killed-walker recursion with the forward open-chain generator."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from perturb import coefficients


def survival(sites,kill):
    sites=tuple(sorted(sites))
    goals=tuple(range(-len(sites),0))
    @lru_cache(None)
    def solve(state):
        moves=[]
        for j,x in enumerate(state):
            if x>goals[j] and (j==0 or state[j-1]<x-1):
                moves.append(state[:j]+(x-1,)+state[j+1:])
        if not moves:
            return F(1)
        return sum(solve(s) for s in moves)/(len(moves)+kill*(0 in state))
    return solve(tuple(max(x,g) for x,g in zip(sites,goals)))


def cubic_pair(pair,kill):
    @lru_cache(None)
    def solve(i,j):
        if j<=-2:
            return F(0)
        runs=[(i,j)] if j==i+1 else [(i,i),(j,j)]
        source=sum(survival((i,j,r+1),kill)-survival((i,j,l-1),kill) for l,r in runs)
        moves=[]
        if i>-4:
            moves.append((i-1,j))
        if j>i+1:
            moves.append((i,j-1))
        return (source+sum(solve(*s) for s in moves))/(len(moves)+kill*(i==0 or j==0))
    return solve(max(-4,pair[0]),pair[1])


def forward_moment(coeff,sites,radius):
    subset={x+radius for x in sites}
    return sum(weight for state,weight in coeff.items() if subset.issubset(state))


if __name__=="__main__":
    for kill in (F(1,3),F(1),F(4)):
        for radius in (4,6):
            forward=coefficients(radius,kill,4)
            tested=0
            for k in range(1,5):
                for sites in combinations(range(-2,3),k):
                    assert forward_moment(forward[k],sites,radius)==survival(sites,kill)
                    tested+=1
            for pair in combinations(range(-2,3),2):
                assert forward_moment(forward[3],pair,radius)==cubic_pair(pair,kill)
            c3=cubic_pair((0,1),kill)
            print(f"kappa={kill} radius={radius} leading_checks={tested} cubic_pair_checks=10 "
                  f"pair_cubic={c3} current_cubic={-kill*c3/(1+kill)}")
