"""Linear finite elements in 1D for one equation that fits many physics.

    c du/dt - 1/x^m d/dx (x^m k du/dx) + s u = f      on a < x < b

m = 0 is a flat wall, m = 1 a cylinder. u can be a temperature, a velocity,
an electric potential or a concentration. k, s, f and c are constants.

Each end takes ("value", u0) or ("robin", h, u_inf): k du/dn = h (u_inf - u).
("robin", 0, 0) is an insulated or symmetry end.
"""
import numpy as np


def assemble(x, k, s=0.0, f=0.0, c=0.0, m=0, left=("robin", 0, 0), right=("robin", 0, 0)):
    n = len(x)
    K, M, F = np.zeros((n, n)), np.zeros((n, n)), np.zeros(n)
    gauss = 0.5 / np.sqrt(3)
    for e in range(n - 1):
        h = x[e + 1] - x[e]
        at = slice(e, e + 2)
        for g in (-gauss, gauss):
            r = x[e] + h * (0.5 + g)
            w = 0.5 * h * r**m
            N = np.array([0.5 - g, 0.5 + g])
            B = np.array([-1.0, 1.0]) / h
            K[at, at] += w * (k * np.outer(B, B) + s * np.outer(N, N))
            M[at, at] += w * c * np.outer(N, N)
            F[at] += w * f * N
    fixed = {}
    for i, end in ((0, left), (n - 1, right)):
        if end[0] == "value":
            fixed[i] = end[1]
        else:
            K[i, i] += end[1] * x[i] ** m
            F[i] += end[1] * x[i] ** m * end[2]
    return K, M, F, fixed


def _solve(A, b, fixed):
    A, b = A.copy(), b.copy()
    for i, value in fixed.items():
        A[i, :] = 0
        A[i, i] = 1
        b[i] = value
    return np.linalg.solve(A, b)


def steady(x, **problem):
    K, _, F, fixed = assemble(x, **problem)
    return _solve(K, F, fixed)


def transient(x, u0, t_end, steps, **problem):
    """Crank-Nicolson with four short implicit steps at the start."""
    K, M, F, fixed = assemble(x, **problem)
    u, dt = np.full(len(x), float(u0)), t_end / steps
    for theta, h, count in ((1.0, dt / 4, 4), (0.5, dt, steps - 1)):
        for _ in range(count):
            u = _solve(M + theta * h * K, (M - (1 - theta) * h * K) @ u + h * F, fixed)
    return u


def flux_in(x, u, **problem):
    """Total flow into the body at the left end, from the balance of the first node.

    Per unit area for m = 0. For m = 1 multiply by 2 pi (per unit length).
    """
    problem = {k: v for k, v in problem.items() if k not in ("left", "right")}
    K, _, F, _ = assemble(x, **problem)
    return (K @ u - F)[0]
