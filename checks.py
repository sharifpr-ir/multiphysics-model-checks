"""Thirteen small models with exact answers, each compared with fem1d.py."""
import csv
import math

import numpy as np

import fem1d

SYM = ("robin", 0, 0)


def value(u):
    return ("value", u)


# ---------- exact values ----------

def slab_centre(fo, terms=60):
    """Centre of a slab after both faces drop from 1 to 0, fo = alpha t / half^2."""
    return sum(4 / math.pi * (-1) ** n / (2 * n + 1)
               * math.exp(-((2 * n + 1) * math.pi / 2) ** 2 * fo) for n in range(terms))


def square_plate(x, y, terms=60):
    """Unit square, side y = 1 at 1, the other three sides at 0."""
    return sum(4 / ((2 * n + 1) * math.pi) * math.sin((2 * n + 1) * math.pi * x)
               * math.sinh((2 * n + 1) * math.pi * y) / math.sinh((2 * n + 1) * math.pi)
               for n in range(terms))


def bimetal_curvature(e1, a1, e2, a2, h, dt):
    """Timoshenko (1925), two layers of equal thickness, total thickness h."""
    n = e1 / e2
    return 24 * (a1 - a2) * dt / (h * (14 + n + 1 / n))


# ---------- independent numerical values that are not 1D elements ----------

def square_plate_fd(n):
    """Five-point finite differences on an n x n grid of cells."""
    N = n - 1
    T = 2 * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)
    A = np.kron(np.eye(N), T) + np.kron(T, np.eye(N))
    b = np.zeros(N * N)
    b[-N:] = 1.0
    u = np.linalg.solve(A, b).reshape(N, N)  # row = y
    return u[n // 2 - 1, n // 2 - 1], u[3 * n // 4 - 1, n // 2 - 1]


def bimetal_section(e1, a1, e2, a2, h, dt):
    """Curvature from zero axial force and zero moment over the section."""
    t = h / 2
    layers = ((e1, a1, 0.0, t), (e2, a2, t, h))
    A = np.zeros((2, 2))
    b = np.zeros(2)
    for e, a, lo, hi in layers:
        s0, s1, s2 = hi - lo, (hi**2 - lo**2) / 2, (hi**3 - lo**3) / 3
        A += e * np.array([[s0, -s1], [s1, -s2]])
        b += e * a * dt * np.array([s0, s1])
    return np.linalg.solve(A, b)[1]


def nusselt_wall_temperature(n):
    """Fully developed laminar pipe flow, constant wall temperature.

    Smallest eigenvalue of (r T')' + b r (1 - r^2) T = 0 by inverse iteration;
    Nu = b / 2.
    """
    x = np.linspace(0, 1, n + 1)
    K, _, _, _ = fem1d.assemble(x, k=1, m=1)
    M = np.zeros_like(K)
    g = math.sqrt(0.6) / 2
    for e in range(n):
        h = x[e + 1] - x[e]
        for p, w in ((-g, 5 / 18), (0, 8 / 18), (g, 5 / 18)):
            r = x[e] + h * (0.5 + p)
            N = np.array([0.5 - p, 0.5 + p])
            M[e:e + 2, e:e + 2] += w * h * r * (1 - r * r) * np.outer(N, N)
    K, M = K[:-1, :-1], M[:-1, :-1]
    u = np.ones(n)
    for _ in range(60):
        u = np.linalg.solve(K, M @ u)
        u /= np.abs(u).max()
    return (u @ K @ u) / (u @ M @ u) / 2


# ---------- the checks ----------

def checks(n=40):
    """Rows: number, model, quantity, unit, exact, numerical (n elements)."""
    rows = []

    def add(number, model, quantity, unit, exact, numerical):
        rows.append((number, model, quantity, unit, exact, float(numerical)))

    grid = np.linspace

    # 1 wall with heat source
    L, k, q = 0.1, 20.0, 1e6
    u = fem1d.steady(grid(0, L, n + 1), k=k, f=q, left=value(20), right=value(20))
    add(1, "wall with a heat source", "highest temperature", "degC", 20 + q * L**2 / (8 * k), u.max())

    # 2 wall between two fluids
    L, k, h1, t1, h2, t2 = 0.2, 0.8, 10.0, 25.0, 25.0, -5.0
    x = grid(0, L, n + 1)
    u = fem1d.steady(x, k=k, left=("robin", h1, t1), right=("robin", h2, t2))
    flux = (t1 - t2) / (1 / h1 + L / k + 1 / h2)
    add(2, "wall between two fluids", "heat flux", "W/m2", flux, h1 * (t1 - u[0]))
    add(2, "wall between two fluids", "inner face temperature", "degC", t1 - flux / h1, u[0])

    # 3 pipe insulation
    r1, r2, k = 0.05, 0.10, 0.05
    x = grid(r1, r2, n + 1)
    u = fem1d.steady(x, k=k, m=1, left=value(200), right=value(50))
    loss = 2 * math.pi * k * 150 / math.log(r2 / r1)
    add(3, "pipe insulation", "heat loss", "W/m", loss, 2 * math.pi * fem1d.flux_in(x, u, k=k, m=1))
    add(3, "pipe insulation", "temperature at r = 75 mm", "degC",
        200 - 150 * math.log(1.5) / math.log(2), np.interp(0.075, x, u))

    # 4 pin fin, insulated tip
    d, L, k, h = 0.005, 0.05, 200.0, 50.0
    x, area = grid(0, L, n + 1), math.pi * d**2 / 4
    p = dict(k=k, s=4 * h / d, f=4 * h / d * 20)
    u = fem1d.steady(x, left=value(100), right=SYM, **p)
    ml = L * math.sqrt(4 * h / (k * d))
    add(4, "pin fin, insulated tip", "tip temperature", "degC", 20 + 80 / math.cosh(ml), u[-1])
    add(4, "pin fin, insulated tip", "heat into the fin", "W",
        k * area * 80 * ml / L * math.tanh(ml), area * fem1d.flux_in(x, u, **p))

    # 5 slab cooled at both faces
    half, k, rho, cp, t = 0.01, 45.0, 7850.0, 475.0, 5.0
    u = fem1d.transient(grid(0, half, n + 1), 100, t, 200, k=k, c=rho * cp, left=SYM, right=value(0))
    add(5, "hot slab, both faces cooled to 0", "centre temperature after 5 s", "degC",
        100 * slab_centre(k / (rho * cp) * t / half**2), u[0])

    # 6 square plate
    centre, upper = square_plate_fd(n)
    add(6, "square plate, one side at 100", "centre temperature", "degC", 25.0, 100 * centre)
    add(6, "square plate, one side at 100", "temperature at x = 0.5, y = 0.75", "degC",
        100 * square_plate(0.5, 0.75), 100 * upper)

    # 7 flow between plates
    gap, mu, mean = 0.002, 1e-3, 0.05
    grad = 12 * mu * mean / gap**2
    x = grid(0, gap, n + 1)
    u = fem1d.steady(x, k=mu, f=1.0, left=value(0), right=value(0))
    scale = mean / (np.sum((u[1:] + u[:-1]) / 2 * np.diff(x)) / gap)
    add(7, "laminar flow between plates", "pressure drop", "Pa/m", grad, scale)
    add(7, "laminar flow between plates", "highest velocity", "m/s", 1.5 * mean, scale * u.max())

    # 8 flow in a pipe
    R, mean = 0.005, 0.1
    x = grid(0, R, n + 1)
    u = fem1d.steady(x, k=mu, f=1.0, m=1, left=SYM, right=value(0))
    r0, r1 = x[:-1], x[1:]
    volume = np.sum((r1 - r0) / 6 * (u[:-1] * (2 * r0 + r1) + u[1:] * (r0 + 2 * r1)))
    scale = mean / (2 * volume / R**2)
    add(8, "laminar flow in a pipe", "pressure drop", "Pa/m", 8 * mu * mean / R**2, scale)
    add(8, "laminar flow in a pipe", "highest velocity", "m/s", 2 * mean, scale * u.max())

    # 9 heat transfer in the same pipe, far from the inlet
    add(9, "developed pipe flow, constant wall temperature", "Nusselt number", "-",
        3.656793, nusselt_wall_temperature(n))

    # 10 coaxial cable
    a, b, eps = 0.0005, 0.00175, 2.25 * 8.8541878e-12
    x = grid(a, b, n + 1)
    u = fem1d.steady(x, k=eps, m=1, left=value(100), right=value(0))
    charge = 2 * math.pi * fem1d.flux_in(x, u, k=eps, m=1)
    add(10, "coaxial cable", "capacitance", "pF/m", 2e12 * math.pi * eps / math.log(b / a), charge / 100 * 1e12)
    add(10, "coaxial cable", "highest field at 100 V", "kV/m",
        0.1 / (a * math.log(b / a)), charge / (2 * math.pi * a * eps) / 1000)

    # 11 wire heated by a current
    R, rho_e, k, h, amp = 0.001, 1.1e-6, 11.3, 100.0, 20.0
    source = rho_e * (amp / (math.pi * R**2)) ** 2
    u = fem1d.steady(grid(0, R, n + 1), k=k, f=source, m=1, left=SYM, right=("robin", h, 20))
    surface = 20 + source * R / (2 * h)
    add(11, "wire heated by a current", "surface temperature", "degC", surface, u[-1])
    add(11, "wire heated by a current", "centre minus surface", "K", source * R**2 / (4 * k), u[0] - u[-1])

    # 12 bimetal strip
    data = (105e9, 19e-6, 141e9, 1.3e-6, 0.001, 50.0)
    add(12, "bimetal strip", "tip deflection", "mm",
        bimetal_curvature(*data) * 0.05**2 / 2 * 1000, abs(bimetal_section(*data)) * 0.05**2 / 2 * 1000)

    # 13 catalyst layer, first-order reaction
    half, D, rate = 0.001, 1e-9, 4e-3
    x = grid(0, half, n + 1)
    u = fem1d.steady(x, k=D, s=rate, left=value(1), right=SYM)
    phi = half * math.sqrt(rate / D)
    add(13, "reaction and diffusion in a layer", "concentration at the closed end, c/c0", "-", 1 / math.cosh(phi), u[-1])
    add(13, "reaction and diffusion in a layer", "effectiveness", "-", math.tanh(phi) / phi,
        fem1d.flux_in(x, u, k=D, s=rate) / (rate * half))
    return rows


def error_percent(row):
    return 100 * abs(row[5] / row[4] - 1)


if __name__ == "__main__":
    rows = checks()
    with open("checks.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["check", "model", "quantity", "unit", "exact"])
        w.writerows([*r[:4], f"{r[4]:.5g}"] for r in rows)
    print(f"{'':3}{'model':48}{'quantity':40}{'exact':>10}{'numerical':>11}{'error %':>9}")
    for r in rows:
        print(f"{r[0]:<3}{r[1]:48}{r[2]:40}{r[4]:>10.5g}{r[5]:>11.5g}{error_percent(r):>9.4f}")
