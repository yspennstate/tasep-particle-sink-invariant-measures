"""Exhaustive checks of graphical comparisons by evolving binary configurations."""
from itertools import product


def jump(bits, bond):
    if bits[bond] == 1 and bits[bond + 1] == 0:
        bits[bond:bond + 2] = [0, 1]
        return 1
    return 0


def signs(first, second):
    return [a - b for a, b in zip(first, second)]


def changes(word):
    nz = [v for v in word if v]
    return sum(a != b for a, b in zip(nz, nz[1:]))


def alternation_checks(n=7):
    totals = [0, 0, 0]
    for site_states in product(range(4), repeat=n):
        first = [v >> 1 for v in site_states]
        second = [v & 1 for v in site_states]
        word = signs(first, second)
        g = changes(word)
        for i in range(n):
            a, b = first[:], second[:]
            if i == n - 1:
                a[n // 2] = b[n // 2] = 0
            else:
                jump(a, i)
                jump(b, i)
            after = signs(a, b)
            assert changes(after) <= g
            totals[0] += 1
            if i not in (0, n - 2):
                continue
            inner = word[1:-1]
            increase = changes(after[1:-1]) - changes(inner)
            if increase > 0:
                assert increase == 1
                incoming = word[0] if i == 0 else word[-1]
                near = inner[:2] if i == 0 else inner[-2:]
                assert incoming and (-incoming in near or not any(near))
                totals[1] += 1
        if g < 3:
            continue
        positions = [i for i, v in enumerate(word) if v]
        i = positions[0]
        j = next(j for j in positions if changes(word[i:j + 1]) == 3)
        a, b = first[:], second[:]
        for _ in range(j - i):
            for bond in range(i + 1, j - 1):
                jump(a, bond)
                jump(b, bond)
        after = signs(a, b)
        assert after[i] == word[i] and after[j] == word[j]
        assert changes(after[i:j + 1]) == 1
        assert g - changes(after) == 2
        totals[2] += 1
    print(f"Pair transitions, including sink: {totals[0]}.")
    print(f"Positive boundary changes satisfying short-pair/empty-gap test: {totals[1]}.")
    print(f"Four-marker interior sorts reducing alternations by two: {totals[2]}.")


def splice_checks(n=7):
    count = 0
    center = n // 2
    for state in product(range(4), repeat=n):
        # 0=common vacancy, 1=red, 2=blue, 3=common particle.
        colors = [c for c in state if c in (1, 2)]
        if colors != sorted(colors):
            continue
        lower = [int(c == 3) for c in state]
        middle = [int(c >= 2) for c in state]
        upper = [int(c >= 1) for c in state]
        for i in range(n):
            l, m, u = lower[:], middle[:], upper[:]
            net = 0
            if i == n - 1:
                l[center] = m[center] = u[center] = 0
            else:
                net = jump(u, i) - jump(l, i)
                jump(m, i)
            new = [a + b + c for a, b, c in zip(l, m, u)]
            assert all(a <= b <= c for a, b, c in zip(l, m, u))
            new_colors = [c for c in new if c in (1, 2)]
            assert new_colors == sorted(new_colors)
            left = state[:center].count(2)
            right = state[center + 1:].count(1)
            dl = net if i == center - 1 else 0
            dr = net if i == center else 0
            assert new[:center].count(2) <= max(0, left - dl)
            assert new[center + 1:].count(1) <= max(0, right + dr)
            count += 1
    print(f"Ordered triple transitions satisfying both reflected count bounds: {count}.")


def tag_checks(n=6):
    count = 0
    for state in product(range(4), repeat=n):
        # 0=empty in all three; 1=only reference; 2=upper and reference;
        # 3=lower, upper and reference.
        lower = [int(v == 3) for v in state]
        upper = [int(v >= 2) for v in state]
        reference = [int(v >= 1) for v in state]
        for original in range(n):
            if state[original] != 2:
                continue
            for ref in range(original + 1):
                if not reference[ref]:
                    continue
                for i in range(n - 1):
                    moved = original
                    if original == i and not upper[i + 1]:
                        moved += 1
                    if original == i + 1 and lower[i]:
                        moved -= 1
                    moved_ref = ref
                    if ref == i and not reference[i + 1]:
                        moved_ref += 1
                    if ref == i + 1 and reference[i]:
                        moved_ref -= 1
                    assert moved >= moved_ref
                    count += 1
    print(f"Tagged discrepancy and homogeneous reference comparisons: {count}.")


if __name__ == "__main__":
    alternation_checks()
    splice_checks()
    tag_checks()
