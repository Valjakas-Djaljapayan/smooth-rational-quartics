#!/usr/bin/env python3
"""Reconstructed supplementary check for Proposition 8.5 (Python 3.8+).

Inputs from the paper are the marked ADE table, the geometric budgets in
(8.1), and the index/degree relation with the quartic companion excluded.
All tests use integers or fractions. The enumeration bounds indices only.
It makes no assertion about the existence of any surface.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import gcd, prod
from typing import NamedTuple


def check(condition, *details):
    # Keep all mathematical checks active even if Python is run with -O.
    if not condition:
        raise AssertionError(details)


s = 5
TOTAL = 4*s - 14 + F(16, s)
MU = F(2*s**3 - 6*s**2 + 7*s - 3, 3)
check((TOTAL, 4*s - 7, MU) == (F(46, 5), 13, 44), "quintic budgets")
check(MU + 2*(4*s-7) - 6*TOTAL == F(74, 5), "theta bound")
LIMIT = int(MU)


class Mark(NamedTuple):
    family: str
    n: int
    j: int
    mu: int
    index: int
    c: F


def marks():
    # A uses n = rank + 1. In D4 all markings are equivalent.
    for n in range(2, LIMIT + 2):
        for j in range(1, n//2 + 1):
            yield Mark("A", n, j, n - 1, n//gcd(n, j), F(j*(n-j), n))
    for n in range(4, LIMIT + 1):
        yield Mark("D", n, 1, n, 2, F(1))
        if n > 4:
            yield Mark("D", n, n, n, 4 if n % 2 else 2, F(n, 4))
    yield Mark("E", 6, 1, 6, 3, F(4, 3))
    yield Mark("E", 7, 1, 7, 2, F(3, 2))


def prime_powers(n):
    """Map each prime divisor q to its full power Q in n."""
    out = {}
    q = 2
    while q*q <= n:
        if n % q == 0:
            power = 1
            while n % q == 0:
                n //= q
                power *= q
            out[q] = power
        q += 1
    if n > 1:
        out[n] = n
    return out


def target(q, Q):
    return 1 if Q == 5 else 3 if q % 4 == 3 else 2


def weight(x, q, Q):
    if x.index % Q:
        return 0
    t = target(q, Q)
    if x.family != "A":
        return 1 if x.family == "D" and Q == 4 else t
    if x.n % (q*Q) == 0:
        return t
    return 2 if x.n != Q and t == 3 else 1


def local_checks(rows):
    # For a given q, a point contributes only when its q-power equals
    # the global maximum. Including every local maximum gives the
    # largest possible nonnegative sum in eq:prime-local.
    factors = set()
    for x in rows:
        check(1 <= x.index <= x.mu + 1, "index", x)
        check(x.index % x.c.denominator == 0, "denominator", x)
        powers = prime_powers(x.index)
        check(prod(powers.values()) == x.index, "factorization", x)
        factors.update(powers.items())
        cost = sum(weight(x, q, Q)*(Q - 1) for q, Q in powers.items())
        check(cost <= x.mu, "eq:prime-local", x, cost)
        if x.family == "A":
            v = list(prime_powers(x.n).values())
            if len(v) > 1:
                check(sum((u-1)*(1 + u % 2) for u in v) <= x.n - 1,
                      "odd-factor inequality", x, v)
    # Every possible maximal prime power occurs on the A row j = 1.
    check(factors == {(q, Q) for n in range(2, LIMIT+2)
                       for q, Q in prime_powers(n).items()}, "prime-power range")
    return factors


def denominator_checks(rows, factors):
    """Exhaust every pattern that would violate sum_x w_(x,Q) >= t_Q."""
    singles = pairs = 0
    for q, Q in sorted(factors):
        t = target(q, Q)
        # The lcm forces at least one point of maximal q-power. At
        # weight < t <= 3 there can be at most two, allowing repetition.
        contributing = [x for x in rows if prime_powers(x.index).get(q) == Q]
        check(contributing and all(weight(x, q, Q) >= 1 for x in contributing),
              "positive weight", q, Q)
        cheap = [x for x in contributing if weight(x, q, Q) < t]
        for k in range(1, t):
            for group in combinations_with_replacement(cheap, k):
                if sum(weight(x, q, Q) for x in group) >= t:
                    continue
                check(TOTAL.denominator % Q != 0, "total denominator", Q)
                for x in group:
                    check(x.c.denominator % Q == 0, "full denominator", x, Q)
                if k == 1:
                    singles += 1
                else:
                    pairs += 1
                    check(t == 3 and q % 4 == 3 and
                          all(x.family == "A" and x.n == Q and x.j % q for x in group),
                          "unit marks", group, q, Q)
                    check(sum(x.j**2 for x in group) % q != 0,
                          "sum of two unit squares", group, q)
                # Independent exact check. Every remaining correction
                # has q-exponent strictly lower than that of Q. Their
                # sum cannot have denominator divisible by Q.
                remainder = TOTAL - sum(x.c for x in group)
                check(remainder.denominator % Q == 0, "cancellation", group, Q)
    check(singles and pairs, "both obstruction cases must occur")
    return singles, pairs


def enumerate_table(factors):
    # Enumerate one prime power (possibly 1) per prime under eq:prime-cost.
    # Do not impose the claimed restrictions on 5, on large primes, or
    # on the powers of 2 and 3 in advance.
    states = {1: 0}
    for q in sorted({q for q, _ in factors}):
        options = [(Q, target(q, Q)*(Q-1)) for p, Q in factors if p == q]
        if q != 5:
            options.append((1, 0))
        states = {i*Q: cost + extra for i, cost in states.items()
                  for Q, extra in options if cost + extra <= LIMIT}
    table = {}
    for i, cost in states.items():
        powers = prime_powers(i)
        check(cost == sum(target(q, Q)*(Q-1) for q, Q in powers.items()),
              "eq:prime-cost", i)
        check(powers.pop(5) == 5, "power of five", i)
        small = powers.pop(2, 1)*powers.pop(3, 1)
        check(len(powers) <= 1 and all(q == Q for q, Q in powers.items()),
              "large prime factors", i)
        P = prod(powers.values())
        R = LIMIT - 4 - sum(target(q, Q)*(Q - 1) for q, Q in powers.items())
        table[P] = max(table.get(P, (0, 0, 0)), (R, small, i))
        if i != 5:  # Corollary 8.2 excludes a quartic companion.
            b = F(4*i, 5)
            check(b.denominator == 1 and 8 <= b <= 672 and b % 4 == 0, "degree", i, b)
    check(table == {1: (40, 72, 360), 7: (22, 24, 840), 11: (10, 6, 330),
                    13: (16, 12, 780), 17: (8, 6, 510)}, "Proposition 8.5", table)
    check(max(states) == 840, "index bound")
    return table


def main():
    rows = list(marks())
    factors = local_checks(rows)
    singles, pairs = denominator_checks(rows, factors)
    table = enumerate_table(factors)
    print("PASS", len(rows), "marked ADE rows and", len(factors), "prime powers")
    print("PASS denominator obstructions for", singles, "singletons and", pairs, "pairs")
    print(" P   R   max(2^a 3^b)   max(i)")
    for P, (R, small, index) in sorted(table.items()):
        print(f"{P:2}  {R:2}   {small:12}   {index:6}")
    print("PASS Proposition 8.5 arithmetic: i <= 840, 8 <= b_min <= 672, 4 divides b_min")


if __name__ == "__main__":
    main()
