import os
import sys
from math import gcd, isqrt

# Product of all primes below 1000: one gcd strips every small factor.
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
# The primes below 1000, decoded lazily only if a small factor shows up.
PRIMES_STR = "2 3 5 7 11 13 17 19 23 29 31 37 41 43 47 53 59 61 67 71 73 79 83 89 97 101 103 107 109 113 127 131 137 139 149 151 157 163 167 173 179 181 191 193 197 199 211 223 227 229 233 239 241 251 257 263 269 271 277 281 283 293 307 311 313 317 331 337 347 349 353 359 367 373 379 383 389 397 401 409 419 421 431 433 439 443 449 457 461 463 467 479 487 491 499 503 509 521 523 541 547 557 563 569 571 577 587 593 599 601 607 613 617 619 631 641 643 647 653 659 661 673 677 683 691 701 709 719 727 733 739 743 751 757 761 769 773 787 797 809 811 821 823 827 829 839 853 857 859 863 877 881 883 887 907 911 919 929 937 941 947 953 967 971 977 983 991 997"
_primes = None


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    # Deterministic Miller-Rabin: proven base sets by size; the last set
    # (Sorenson-Webster) decides every n < 2^64, hence every n here.
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    s = ((n - 1) & (1 - n)).bit_length() - 1
    d = (n - 1) >> s
    for a in bases:
        if a >= n:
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


def rho(n):
    # Pollard-Brent, batch gcd every 128 steps, deterministic c = 1, 2, ...
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                m = 128 if r - k > 128 else r - k
                for _ in range(m // 8):
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    d8 = x - y
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * d8 % n
                for _ in range(m % 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1


def factor_into(n, out):
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        # Perfect powers first: isqrt/cbrt are far cheaper than Miller-Rabin,
        # and a prime square/cube would otherwise cost a full rho run.
        r = isqrt(m)
        if r * r == m and r > 1:
            stack.append(r)
            stack.append(r)
            continue
        t = round(m ** (1 / 3))
        if t > 1:
            c = t * t * t
            if c != m:
                t += 1 if c < m else -1
                c = t * t * t
            if c == m and t > 1:
                stack.append(t)
                stack.append(t)
                stack.append(t)
                continue
        if is_prime(m):
            out.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def solve_one(x):
    global _primes
    out = []
    g = gcd(x, PRIMORIAL)
    if g > 1:
        if _primes is None:
            _primes = list(map(int, PRIMES_STR.split()))
        for p in _primes:
            if p * p > g:
                break
            if g % p == 0:
                while x % p == 0:
                    x //= p
                    out.append(p)
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if g > 1:
            # Leftover is a single prime below 1000.
            p = g
            while x % p == 0:
                x //= p
                out.append(p)
    if x > 1:
        factor_into(x, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = None
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        stem = name[:-3] if name.endswith(".in") else name
        out_path = "/output/" + stem + ".out"
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    n = nums[0]
    cache = {}
    lines = []
    for x in nums[1:n + 1]:
        line = cache.get(x)
        if line is None:
            line = solve_one(x)
            cache[x] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as f:
            f.write(text)


main()
