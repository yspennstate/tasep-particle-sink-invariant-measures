"""Exact local generator certificates for the canonical half-density current at kappa=1.

With --generate FILE, use scipy/HiGHS to propose coefficients. With just FILE,
check every inequality using integers in the Python standard library.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path


def stationary_terms(state, n, exterior_left, exterior_right):
    """All rate-one changes to the window for this configuration and exterior."""
    if exterior_left and not state & 1:
        yield state | 1
    for i in range(n - 1):
        if state >> i & 3 == 1:
            yield state ^ (3 << i)
    last = 1 << (n-1)
    if not exterior_right and state & last:
        yield state ^ last
    centre = 1 << (n//2)
    if state & centre:
        yield state ^ centre


def fluxes(state, n):
    return (int(state >> (n//2-1) & 3 == 1),
            int(state >> (n//2) & 3 == 1))


def occupations(state):
    s = state
    while s:
        yield s
        s = (s-1) & state


def fit(n, direction):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    size = 1 << n
    # Variables are the potential V, a free multiplier for J_in, an upper
    # bound, and nonnegative multipliers for all occupied-set inequalities.
    flux_index, upper_index, mult_start = size, size+1, size+2
    rows, cols, data, rhs = [], [], [], []
    def add(col, value):
        rows.append(len(rhs))
        cols.append(col)
        data.append(value)
    for state in range(size):
        hin, hout = fluxes(state,n)
        for l in range(2):
            for r in range(2):
                moves = list(stationary_terms(state,n,l,r))
                if moves:
                    add(state,-len(moves))
                for target in moves:
                    add(target,1)
                add(flux_index,hin-0.25)
                add(upper_index,-1)
                # Shift the objective by sum u[S]*2^(-|S|) to keep this sparse.
                for subset in occupations(state):
                    add(mult_start+subset-1,-1)
                rhs.append(-direction*hout)
    nvars = mult_start+size-1
    matrix = coo_matrix((data,(rows,cols)),shape=(len(rhs),nvars)).tocsr()
    obj = np.zeros(nvars)
    obj[upper_index] = 1
    for s in range(1,size):
        obj[mult_start+s-1]=2.0**-s.bit_count()
    bounds = [(0,0)] + [(None,None)]*(size+1) + [(0,None)]*(size-1)
    assert len(bounds)==nvars
    answer = linprog(obj,A_ub=matrix,b_ub=rhs,bounds=bounds,
                     method="highs-ds",options={"threads":1})
    if not answer.success:
        raise RuntimeError(answer.message)
    scale = 1 << 24
    nums = [round(float(x)*scale) for x in answer.x]
    return dict(n=n, sign=direction, scale=scale, V=nums[:size],
                lam=nums[flux_index],
                u={s:nums[mult_start+s-1] for s in range(1,size)
                   if nums[mult_start+s-1] > 0})


def verify(cert):
    n, sign, scale = cert["n"],cert["sign"],cert["scale"]
    size = 1 << n
    vals, lam = cert["V"],cert["lam"]
    u = {int(s):v for s,v in cert["u"].items()}
    assert sign in (-1,1) and n>=3 and n%2==1 and scale>0 and len(vals)==size
    assert all(0<s<size and v>=0 for s,v in u.items())
    # Use the common denominator 2^n * scale. No floating operations.
    common = size*scale
    shift = sum(v*(size >> s.bit_count()) for s,v in u.items())
    worst = None
    for state in range(size):
        hin,hout = fluxes(state,n)
        base = sign*hout*common + lam*(4*hin-1)*(size//4) + shift
        base -= size*sum(u.get(s,0) for s in occupations(state))
        for l in range(2):
            for r in range(2):
                lv = sum(vals[t]-vals[state] for t in stationary_terms(state,n,l,r))
                value = base + size*lv
                worst = value if worst is None else max(worst,value)
    return sign*Fraction(worst,common)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--generate',action='store_true')
    parser.add_argument('--n',type=int,default=7)
    parser.add_argument('file',type=Path)
    args=parser.parse_args()
    if args.generate:
        certs=[fit(args.n,s) for s in [-1,1]]
        args.file.write_text(json.dumps(certs,separators=(',',':'))+'\n')
    certs=json.loads(args.file.read_text())
    for cert in certs:
        value=verify(cert)
        label='lower' if cert['sign']==-1 else 'upper'
        print(f'{label} {value} = {float(value):.12f} '
              f'({4*(1<<cert["n"])} binary environments)')
