"""Exact 5-site stationary distributions for unequal and matched reservoirs."""
from fractions import Fraction as F
from functools import lru_cache


@lru_cache(None)
def currents(entry, reservoir, sink, n=5):
    size = 1 << n
    matrix = [[F(0) for _ in range(size + 1)] for _ in range(size)]
    site = 1 << (n // 2)
    last = 1 << (n - 1)
    for state in range(size):
        moves = []
        if not state & 1:
            moves.append((state | 1, entry))
        if state & last:
            moves.append((state ^ last, 1 - reservoir))
        if state & site:
            moves.append((state ^ site, sink))
        for i in range(n - 1):
            if (state >> i) & 3 == 1:
                moves.append((state ^ (3 << i), F(1)))
        for nxt, rate in moves:
            matrix[nxt][state] += rate
            matrix[state][state] -= rate
    matrix[-1] = [F(1)] * (size + 1)
    for col in range(size):
        pivot = next(row for row in range(col, size) if matrix[row][col])
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        divisor = matrix[col][col]
        matrix[col] = [v / divisor for v in matrix[col]]
        for row in range(size):
            factor = matrix[row][col]
            if row != col and factor:
                matrix[row] = [a - factor * b for a, b in zip(matrix[row], matrix[col])]
    weights = [row[-1] for row in matrix]
    assert min(weights) >= 0 and sum(weights) == 1
    incoming = entry * sum(p for state, p in enumerate(weights) if not state & 1)
    outgoing = (1 - reservoir) * sum(p for state, p in enumerate(weights) if state & last)
    killed = sink * sum(p for state, p in enumerate(weights) if state & site)
    assert incoming == outgoing + killed
    for i in range(n - 1):
        flux = sum(p for state, p in enumerate(weights) if (state >> i) & 3 == 1)
        assert flux == (incoming if i < n // 2 else outgoing)
    return incoming, outgoing


def main():
    count = 0
    densities = (F(1, 10), F(1, 5), F(1, 2), F(4, 5), F(9, 10))
    for sink in (F(1, 10), F(1)):
        for a in densities:
            for b in densities:
                middle = currents(a, b, sink)
                matched_a = currents(a, a, sink)
                matched_b = currents(b, b, sink)
                for m, x, y in zip(middle, matched_a, matched_b):
                    if a <= b:
                        assert m <= min(x, y)
                    if a >= b:
                        assert m >= max(x, y)
                    count += 1
    print(f"Stationary systems solved exactly: {currents.cache_info().currsize}.")
    print(f"Matched-reservoir current comparisons: {count}, all passed.")
    print("Every internal bond matched its side's endpoint flux; sink balance was exact.")


if __name__ == "__main__":
    main()
