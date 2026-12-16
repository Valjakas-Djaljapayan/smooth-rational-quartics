#!/usr/bin/env python3
"""Reconstruction of the ribbon calculations in Section 6 of
"Smooth rational quartics and set-theoretic complete intersections".

Run with Python 3.8 or later, using only the standard library. All checks
are identities in a polynomial ring over Q. The geometric hypotheses
about the ribbon, the conductor and the marked tangent are inputs.
"""
from fractions import Fraction as F


class Poly:
    """Sparse polynomial. A sorted tuple of names represents a monomial."""

    def __init__(self, x=0):
        if isinstance(x, dict):
            self.terms = {m: c for m, c in x.items() if c}
        elif isinstance(x, str):
            self.terms = {(x,): F(1)}
        else:
            self.terms = {(): F(x)} if x else {}

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __add__(self, other):
        terms = self.terms.copy()
        for m, c in self.cast(other).terms.items():
            terms[m] = terms.get(m, 0) + c
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        terms = {}
        for m, c in self.terms.items():
            for n, d in self.cast(other).terms.items():
                key = tuple(sorted(m + n))
                terms[key] = terms.get(key, 0) + c*d
        return Poly(terms)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("A polynomial exponent must be a nonnegative integer")
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result

    def coeff(self, variable, degree):
        return Poly({tuple(i for i in m if i != variable): c
                     for m, c in self.terms.items() if m.count(variable) == degree})


def check(label, actual, expected):
    """Use explicit exceptions so checks also run under python -O."""
    if isinstance(actual, (list, tuple)):
        if len(actual) != len(expected):
            raise AssertionError(label + " has the wrong length")
        for i, (x, y) in enumerate(zip(actual, expected)):
            check(f"{label}[{i}]", x, y)
    else:
        difference = (Poly.cast(actual) - expected).terms
        if difference:
            raise AssertionError(f"{label} has nonzero difference {difference}")


def quadrics(z):
    w, x, y, t, u = z
    return (w*y - x*x, w*t - x*y, w*u - y*y, x*t - y*y, x*u - y*t, y*u - t*t)


def net(z):
    q2, _, q4, q4p, _, q6 = quadrics(z)
    return (q2, q4 - 2*q4p, q6)


def det2(A):
    return A[0][0]*A[1][1] - A[0][1]*A[1][0]


def det3(A):
    return sum((-1)**j * A[0][j] *
               det2([[r[i] for i in range(3) if i != j] for r in A[1:]])
               for j in range(3))


def gram(Q, vectors):
    """Polarization for the convention Q(z) = z^t A z."""
    return [[(Q([s+t for s, t in zip(x, y)]) - Q(x) - Q(y))*F(1, 2)
             for y in vectors] for x in vectors]


def main():
    a, b, c, v, h = map(Poly, ("a", "b1", "c", "v", "h"))
    R = [v**i for i in range(5)]
    D = [0] + [i*v**(i-1) for i in range(1, 5)]

    def direction(A, B, C):
        return [0, 0, A, B+2*A*v, C+2*B*v+3*A*v**2]

    def derivatives(V):
        return [q.coeff("h", 1) for q in quadrics([r+h*u for r, u in zip(R, V)])]

    V = direction(a, b, c)
    check("normal coordinates", [V[i+2]-2*v*V[i+1]+v**2*V[i] for i in range(3)], [a,b,c])
    check("quadrics on R", quadrics(R), [0]*6)
    check("tangent derivatives", derivatives(D), [0]*6)
    check("directional derivatives", derivatives(V),
          [a, a*v+b, a*v**2+2*b*v+c, b*v, b*v**2+c*v, c*v**2])
    print("PASS: normal coordinates and all six directional derivatives")

    # The quadrics are independent by the monomials z0*z2, z0*z3,
    # z0*z4, z1*z3, z1*z4, z2*z4, respectively.
    z = [Poly("z"+str(i)) for i in range(5)]
    monomials = [(0,2), (0,3), (0,4), (1,3), (1,4), (2,4)]
    check("independent quadrics",
          [[q.terms.get(("z"+str(i), "z"+str(j)), 0) for i, j in monomials]
           for q in quadrics(z)], [[int(i == j) for i in range(6)] for j in range(6)])
    # Both images contain 1, v, v^2 and have no higher powers.
    # The three independent relations in each case are thus a kernel basis.
    rank1 = derivatives(direction(1, 0, 0))
    check("rank-one functional", rank1, [1, v, v**2, 0, 0, 0])
    V0 = direction(0, 1, 0)
    rank2 = derivatives(V0)
    check("rank-two functional", rank2, [0, 1, 2*v, v, v**2, 0])
    check("uniform net kernel", [rank2[0], rank2[2]-2*rank2[3], rank2[5]], [0]*3)
    check("net under parameter reversal", net(z[::-1]), net(z)[::-1])
    print("PASS: both derivative kernels and the net in eq:uniformnet")

    lam, mu, nu = map(Poly, ("lambda", "mu", "nu"))

    def Q(X):
        q, r, s = net(X)
        return lam*q + mu*r + nu*s

    # The entire tangent-plane restriction includes the radical row for R.
    T = gram(Q, [R, D, V0])
    A, B, C = -(lam+2*mu*v**2+nu*v**4), -(mu+nu*v**2), -nu
    check("tangent restriction", T, [[0,0,0], [0,A,B], [0,B,C]])
    M = [r[1:] for r in T[1:]]
    delta = lam*nu - mu**2
    check("det M_v", det2(M), delta)
    check("recover parameters", [-A+2*B*v**2-C*v**4, -B+C*v**2, -C], [lam,mu,nu])
    alpha, beta, gamma = map(Poly, ("alpha", "beta", "gamma"))
    p = [alpha*r+beta*d+gamma*u for r, d, u in zip(R,D,V0)]
    first, second = A*beta+B*gamma, B*beta+C*gamma
    check("polar pairing with R prime", gram(Q, [D,p])[0][1], first)
    check("isotropic kernel identity", Q(p)-beta*first, gamma*second)
    check("determinant obstruction", A*second-B*first, gamma*delta)
    print("PASS: tangent-plane matrix, determinant and kernel identities")

    # In the order (z0,z2,z4 | z1,z3) the ambient form is block diagonal.
    basis = [[int(i == j) for j in range(5)] for i in [0,2,4,1,3]]
    H = gram(Q, basis)
    E, O = [r[:3] for r in H[:3]], [r[3:] for r in H[3:]]
    check("mixed blocks", [H[i][j] for i in range(5) for j in range(5)
                           if (i < 3) != (j < 3)], [0]*12)
    half = F(1, 2)
    check("even block", E, [[0,half*lam,half*mu], [half*lam,mu,half*nu],
                            [half*mu,half*nu,0]])
    check("odd block", O, [[-lam,-mu], [-mu,-nu]])
    check("even determinant", det3(E), half*half*mu*delta)
    check("odd determinant", det2(O), delta)
    # When delta=0 and Q is nonzero, lambda or nu is nonzero.
    # These minors then give ranks exactly two and one, including mu=0.
    check("even principal minors",
          [det2([r[:2] for r in E[:2]]), det2([r[1:] for r in E[1:]])],
          [-(half*lam)**2, -(half*nu)**2])
    check("odd diagonal", [O[0][0], O[1][1]], [-lam,-nu])
    print("PASS: even and odd blocks, determinants and rank witnesses")


if __name__ == "__main__":
    main()
