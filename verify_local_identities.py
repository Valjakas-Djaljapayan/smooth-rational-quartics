#!/usr/bin/env python3
"""Reconstruction for Lemma 3.2 and Corollary 8.4, using only Python's standard library.

For each marked diagram solve the Cartan system by leaf elimination.
Compute gradient orders independently from the displayed local equations.
Checks are finite and do not prove the analytic classification of marked pairs.
"""
import argparse
from fractions import Fraction as F
from math import gcd


def check(ok, item):
    if not ok:
        raise AssertionError(item)


def diagram(arms):
    # Node 0 is the central vertex. Append each arm from the centre outwards.
    adj = [[]]
    ends = []
    for size in arms:
        v = 0
        for _ in range(size):
            u = len(adj)
            adj.append([v])
            adj[v].append(u)
            v = u
        ends.append(v)
    return adj, ends


def column(graph, mark):
    """Solve (2 Id - adjacency) x = e_mark exactly, then check every equation."""
    n = len(graph)
    piv, rhs = [F(2)] * n, [F(i == mark) for i in range(n)]
    for i in range(n - 1, 0, -1):
        parent = graph[i][0]
        check(piv[i] > 0, ('pivot', n, mark, i))
        piv[parent] -= 1 / piv[i]
        rhs[parent] += rhs[i] / piv[i]
    check(piv[0] > 0, ('pivot', n, mark, 0))
    x = [rhs[0] / piv[0]]
    for i in range(1, n):
        x.append((rhs[i] + x[graph[i][0]]) / piv[i])
    for i, nbrs in enumerate(graph):
        check(2*x[i] - sum(x[j] for j in nbrs) == int(i == mark), ('Cartan', n, i, mark))
    den = 1
    for v in x:
        den = den * v.denominator // gcd(den, v.denominator)
    return x[mark], den


def order(terms):
    # Each tuple represents (real + imaginary*i) u^a v^b t^c.
    # Restrict all partial derivatives to u=v=0 and combine like terms.
    series = {}
    for re, im, a, b, c in terms:
        check(a + b > 0, 'the marked curve must lie on the equation')
        for s, degree in enumerate((a, b, c)):
            if not degree or a != int(s == 0) or b != int(s == 1):
                continue
            key = s, c - int(s == 2)
            r, i = series.get(key, (0, 0))
            series[key] = r + re*degree, i + im*degree
    return min(k for (_, k), coeff in series.items() if coeff != (0, 0))


def rows(limit):
    for mu in range(1, limit + 1):
        n = mu + 1
        graph, _ = diagram([mu-1])
        for j in range(1, n//2 + 1):
            f = [(1,0,1,1,0), (1,0,1,0,j), (1,0,0,1,n-j)]
            yield ('A',mu,j), graph, j-1, f, j, F(j*(n-j),n), n//gcd(n,j)
        if mu < 4:
            continue
        graph, (long, left, right) = diagram([mu-3,1,1])
        f = [(1,0,0,2,0), (1,0,1,0,2), (1,0,mu-1,0,0)]
        yield ('D',mu,1), graph, long, f, 2, F(1), 2
        j = mu//2
        f = [(1,0,0,2,0), (0,2,1-mu%2,mu%2,j), (1,0,2,0,1)]
        for mark in (left, right):
            yield ('D',mu,mu), graph, mark, f, j, F(mu,4), 4 if mu%2 else 2
    for mu in (6,7):
        if limit < mu:
            continue
        graph, ends = diagram([mu-4,2,1])
        f = [(1,0,0,2,0),(1,0,3,0,0)]
        if mu == 6:
            for mark in ends[:2]:
                yield ('E',6,1), graph, mark, f+[(0,2,0,1,2)], 2, F(4,3), 3
        else:
            yield ('E',7,1), graph, ends[0], f+[(1,0,1,0,3)], 3, F(3,2), 2


def verify(limit):
    theta_zero, tight = set(), set()
    count = 0
    for name, graph, mark, f, expected_r, expected_c, expected_index in rows(limit):
        family, mu, j = name
        c, index = column(graph, mark)
        r = order(f)
        check((r,c,index) == (expected_r,expected_c,expected_index), (name,r,c,index))
        check(index % c.denominator == 0 and index <= mu+1, ('index',name))
        theta = mu + 2*r - 6*c
        check(theta >= 0 and 2*c <= mu, ('inequality',name,theta,c))
        if family == 'A':
            n = mu+1
            check(theta == n-1-4*j+F(6*j*j,n), ('A identity', name))
            if j == 1:
                check(theta == F((n-2)*(n-3),n), ('factorization',name))
        if theta == 0:
            theta_zero.add(name)
        if 2*c == mu:
            tight.add(name)
        count += 1
    check(theta_zero == {('A',k,1) for k in (1,2) if k <= limit}, theta_zero)
    check(tight == {('A',1,1)}, tight)
    expected = sum((mu+1)//2 for mu in range(1,limit+1))
    expected += 3*max(0,limit-3) + 2*(limit>=6) + (limit>=7)
    check(count == expected, (count,expected))
    print('PASS marked ADE through rank %d: %d marked vertices including symmetries' % (limit,count))
    print('Theta = 0:', sorted(theta_zero))
    print('2c = mu:', sorted(tight))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-rank', type=int, default=64,
                        help='default 64 covers both paper bounds 19 and 44')
    args = parser.parse_args()
    if args.max_rank < 1:
        parser.error('rank must be positive')
    verify(args.max_rank)
