import os
from math import gcd, isqrt

# Primes below 1000: trial division is done with one gcd against their
# product (the primorial); the primes themselves are only walked when
# that gcd says a small factor is actually present.
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
_SMALL_SET = frozenset(_SMALL)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin base sets by size. The seven-base set is
# proven for every n < 2^64; the smaller sets are proven below their
# thresholds. Callers guarantee n is odd and coprime to _PRIMORIAL
# (or handle small n before calling).
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 1009:
        return n in _SMALL_SET
    if n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = _BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """One nontrivial factor of composite n (Pollard rho, Brent cycles)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = 0
        x = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                m = 128 if r - k > 128 else r - k
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # degenerate polynomial for this n; try the next


def _classify(m, idx, out, work):
    """Route m: prime -> out[idx], square -> recurse, else batch work."""
    stack = [m]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        # Square check first: one isqrt is cheaper than the Miller-Rabin
        # rounds a prime square would otherwise burn before rho.
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out[idx].append(m)
            continue
        work.append((idx, m))


def _batch_split(work, out):
    """Split every composite in work [(idx, m), ...] into prime factors.

    Rho runs on the product P of a group of moduli at once: one
    iteration modulo P advances the sequence modulo every member
    (CRT projection), so a group of 8 costs far less than 8 separate
    runs. When a batched gcd exposes a factor, that member is split
    and P is rebuilt from the survivors; reducing y and x modulo the
    new P keeps every survivor's sequence (and progress) intact.
    """
    while work:
        items, work = work[:8], work[8:]
        P = 1
        for _, m in items:
            P *= m
        y = 2
        c = 1
        r = 1
        while items:
            x = y
            for _ in range(r):
                y = (y * y + c) % P
            k = 0
            while k < r and items:
                ys = y
                q = 1
                m_ = 128 if r - k > 128 else r - k
                for _ in range(m_):
                    y = (y * y + c) % P
                    q = q * (x - y) % P
                g = gcd(q, P)
                k += 128
                if g == 1:
                    continue
                survivors = []
                for idx, m in items:
                    d = gcd(g, m)
                    if d == 1:
                        survivors.append((idx, m))
                        continue
                    if d == m:
                        # Both factors surfaced in this segment (or the
                        # sequence closed mod m): replay it step by step.
                        yy = ys % m
                        xx = x % m
                        d = 1
                        for _ in range(m_):
                            yy = (yy * yy + c) % m
                            d = gcd(xx - yy, m)
                            if d > 1:
                                break
                        if d == 1 or d == m:
                            d = _brent(m)
                    extra = []
                    _classify(d, idx, out, extra)
                    _classify(m // d, idx, out, extra)
                    survivors.extend(extra)
                items = survivors
                if items:
                    P = 1
                    for _, m in items:
                        P *= m
                    y %= P
                    x %= P
            r <<= 1
            if r > 1 << 21:
                # Far past any expected cycle: finish singly.
                for idx, m in items:
                    d = _brent(m)
                    extra = []
                    _classify(d, idx, out, extra)
                    _classify(m // d, idx, out, extra)
                    work.extend(extra)
                items = []


def _factor_all(numbers):
    # Factor each distinct value once; duplicates share the result.
    uniq = list(dict.fromkeys(numbers))
    out = [[] for _ in uniq]
    work = []
    for idx, n in enumerate(uniq):
        m = n
        if gcd(m, _PRIMORIAL) > 1:
            for p in _SMALL:
                while m % p == 0:
                    out[idx].append(p)
                    m //= p
                if m == 1 or p * p > m:
                    break
        if m > 1:
            _classify(m, idx, out, work)
    _batch_split(work, out)
    done = {}
    for idx, n in enumerate(uniq):
        out[idx].sort()
        done[n] = out[idx]
    return [done[n] for n in numbers]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data[1:]]
    lines = [
        " ".join(map(str, factors)) for factors in _factor_all(numbers)
    ]
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, name[:-3] + ".out")
    with open(path, "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")
    os.chmod(path, 0o644)


if __name__ == "__main__":
    main()
