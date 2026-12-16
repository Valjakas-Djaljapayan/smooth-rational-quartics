#!/usr/bin/env python3
"""Reconstruction of the numerical check for Theorem 7.1, equation (weights).

Run with Python 3.8+ using the standard library. The rank budget, allowed
marks and transverse types are inputs from the manuscript. The final
geometric exclusion of the surviving case is outside this computation.
"""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from typing import NamedTuple

BUDGET = 8


def check(condition, witness):
    if not condition:
        raise AssertionError(witness)


class Row(NamedTuple):
    label: str
    m: int  # sum of ranks on R
    a: Q    # correction on D at the common point
    b: Q    # total correction on R
    g: Q    # D.R

    @property
    def weight(self):
        return self.g / (3 - self.b)

    @property
    def gap(self):
        return self.m - 2 * self.a + 4 - 2 * self.weight * (5 + self.g)


def end(rank):
    """A-rank end correction, including a smooth root at rank zero."""
    return Q(rank, rank + 1)


def isolated_marks(rank):
    """Lemma 3.2, a single singular point on R away from D."""
    for j in range(1, (rank + 1) // 2 + 1):
        yield f"A{rank}({j})", Q(j * (rank + 1 - j), rank + 1)
    if rank >= 4:
        yield f"D{rank}(first)", Q(1)
    if rank >= 5:
        yield f"D{rank}(last)", Q(rank, 4)
    if rank in (6, 7):
        yield f"E{rank}", {6: Q(4, 3), 7: Q(3, 2)}[rank]


def candidates(kind):
    # The common point is smooth. In the nodal case the two root
    # positions may be exchanged, so use unordered ranks u <= v.
    if kind == "nodal":
        for u, v in combinations_with_replacement(range(BUDGET + 1), 2):
            if u + v <= BUDGET:
                yield Row(f"smooth with roots {u},{v}", u + v, Q(0),
                          end(u) + end(v), Q(1))
    else:
        yield Row("smooth with no marks", 0, Q(0), Q(0), Q(1))
        for m in range(1, BUDGET + 1):
            for label, b in isolated_marks(m):
                yield Row("smooth with " + label, m, Q(0), b, Q(1))

    # Equation (mixedA). Number from the end on R, or from the end
    # on D when R has an interior mark. Only a nodal fibre permits
    # a second singular point (rank k) on R.
    for n in range(2, BUDGET + 2):
        for j in range(1, n):
            g = Q(n - j, n)
            other = j * g
            max_k = BUDGET - (n - 1) if kind == "nodal" else 0
            for k in range(max_k + 1):
                yield Row(f"A{n-1} R-end, j={j}, k={k}", n - 1 + k,
                          other, end(n - 1) + end(k), g)
            if kind == "cuspidal" and 1 < j < n - 1:
                yield Row(f"A{n-1} D-end, j={j}", n - 1,
                          end(n - 1), other, g)

    # Mixed D-type possibilities up to exchanging D and R.
    if kind == "cuspidal":
        for n in range(4, BUDGET + 1):
            for a, b in sorted({(Q(1), Q(1)), (Q(1), Q(n, 4)),
                                (Q(n, 4), Q(1))}):
                yield Row(f"D{n} a={a}, b={b}", n, a, b, Q(1, 2))


def verify(kind):
    raw = list(candidates(kind))
    rows = [r for r in raw if r.b < 3 and 0 < r.weight < 1]
    for r in rows:
        check(0 <= r.m <= BUDGET and r.g > 0, r)
        check(r.g == r.weight * (3 - r.b), r)
        check(r.gap >= 0, ("negative local gap", kind, r))
    zeros = {(r.label, r.weight) for r in rows if r.gap == 0}
    expected = ({("smooth with roots 0,0", Q(1, 3)),
                 ("smooth with roots 1,1", Q(1, 2))} if kind == "nodal"
                else {("smooth with no marks", Q(1, 3))})
    check(zeros == expected, ("unexpected zero gaps", kind, zeros))

    # Use the original weights and rank inequality directly. Do not
    # preselect zero-gap rows. The transverse type is common to both R_i.
    survivors = []
    for r, s in combinations_with_replacement(rows, 2):
        if r.weight + s.weight != 1:
            continue
        c_d = 3 - r.weight * r.g - s.weight * s.g
        remaining = c_d - r.a - s.a
        required = r.m + s.m + 2 * remaining
        check(r.gap + s.gap == required - BUDGET, (r, s, c_d))
        if remaining >= 0 and required <= BUDGET:
            survivors.append((r, s, c_d, required))

    target = Row("smooth with roots 1,1", 2, Q(0), Q(1), Q(1))
    wanted = [(target, target, Q(2), Q(8))] if kind == "nodal" else []
    check(survivors == wanted, ("unexpected pair", kind, survivors))
    print(f"{kind} — {len(raw)} raw rows, {len(rows)} admissible rows, "
          f"{len(zeros)} zero gaps, {len(survivors)} surviving unordered pair(s)")
    for r, s, c_d, required in survivors:
        print(f"  {r.label} / {s.label}, weights ({r.weight}, {s.weight}), "
              f"c_D={c_d}, rank required={required}")


if __name__ == "__main__":
    for transverse_type in ("nodal", "cuspidal"):
        verify(transverse_type)
    print("PASS — the sole numerical case has two A1 points away from D on each R.")
