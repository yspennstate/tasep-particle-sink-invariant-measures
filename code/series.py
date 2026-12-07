"""Forward finite open TASEP stationary Taylor coefficients in exact fractions."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations


def solve(n, kappa, degree=3):
    origin = n // 2
    centre = 1 << origin
    last = 1 << (n - 1)
    states = []
    for count in range(1, degree + 1):
        for occupied in combinations(range(n), count):
            mask = sum(1 << i for i in occupied)
            distance = sum(n - i for i in occupied)
            states.append((distance, mask))
    states.sort(reverse=True)
    transitions = {}
    for _, mask in states:
        jumps = []
        for i in range(n - 1):
            if mask >> i & 3 == 1:
                jumps.append((mask ^ (3 << i), 1))
        if mask & last:
            jumps.append((mask ^ last, 1))
        if mask & centre:
            jumps.append((mask ^ centre, kappa))
        transitions[mask] = (jumps, sum(rate for _, rate in jumps))
    coefficients = []
    old = {0: F(1)}
    for order in range(1, degree + 1):
        # Row-vector stationary equations at this order. The derivative
        # of the generator adds left entry and subtracts right exit.
        forcing = defaultdict(F)
        for mask, value in old.items():
            if not mask & 1:
                forcing[mask | 1] += value
                forcing[mask] -= value
            if mask & last:
                forcing[mask ^ last] -= value
                forcing[mask] += value

        new = {}
        for _, mask in states:
            value = forcing[mask]
            if not value:
                continue
            jumps, escape_rate = transitions[mask]
            mass = value / escape_rate
            new[mask] = mass
            for target, rate in jumps:
                forcing[target] += mass * rate
        assert forcing[0] == 0
        new[0] = -sum(new.values())
        incoming = sum(v for m, v in new.items() if m >> (origin-1) & 3 == 1)
        outgoing = sum(v for m, v in new.items() if m >> origin & 3 == 1)
        occupancy = sum(v for m, v in new.items() if m & centre)
        pair = sum(v for m, v in new.items() if m >> origin & 3 == 3)
        assert incoming - outgoing == kappa * occupancy
        assert (1+kappa)*outgoing == incoming - kappa*pair
        coefficients.append((incoming,outgoing,pair))
        old = new
    return coefficients


if __name__ == '__main__':
    print('n,kappa,J1,J2,J3,pair2,pair3')
    reported_cubic = {F(1,3): F(4206537,32112640), F(1): F(5705,36864),
                      F(4): F(75247,1968750)}
    for n in [9, 13, 21]:
        for k in [F(1,256), F(1,3), F(1,2), F(1), F(4), F(16)]:
            c = solve(n,k)
            b = (2+k)/(2*(1+k)**3)
            assert [row[0] for row in c] == [1,-1,0]
            assert c[0][1] == 1/(1+k)
            assert c[1][1] == -(1+k*b)/(1+k)
            assert c[1][2] == b
            if k in reported_cubic:
                assert c[2][1] == reported_cubic[k]
            print(n,k,c[0][1],c[1][1],c[2][1],c[1][2],c[2][2],
                  sep=',',flush=True)
