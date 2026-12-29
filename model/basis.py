"""One real LU at a time. Rational Arnoldi batches for untrusted Radau witnesses."""

from model import np, sp, resource, time
import math, sys, struct
from scipy.special import roots_jacobi


def bern(d, t):
    return np.array(
        [math.comb(d, j) * t**j * (1 - t) ** (d - j) for j in range(d + 1)]
    ).T


def radau(d):
    t = np.r_[(1 + roots_jacobi(d - 1, 1, 0)[0]) / 2, 1.0]
    B = bern(d, t)[:, 1:]
    der = d * bern(d - 1, t) @ np.diff(np.eye(d + 1), axis=0)[:, 1:]
    return np.linalg.solve(B, der), np.linalg.solve(B, np.ones(d))


def groups(duration, cap, grade, num):
    # exact integer picoseconds
    t = 0
    step = 120
    end = duration * 10**12
    while t < end:
        group = []
        for j in range(num if step < cap else 2000):
            stop = min(t + step, end)
            if end - stop < step // 3:
                stop = end
            group.append((t, stop))
            t = stop
            if t == end:
                break
            step = min(cap, round(step * grade))
            if step == cap and group[0][1] - group[0][0] < cap:
                break
        yield group


def krylov(A, lu, sigma, y, v, m):
    V = np.empty((m + 1, len(y)))
    H = np.zeros((m + 1, m))
    z = lu(A @ y) / y
    beta = np.linalg.norm(z)
    V[0] = z / beta
    scale = sigma * y / v
    for j in range(m):
        u = lu(V[j] * scale) / y
        B = V[: j + 1]
        for _ in range(2):
            c = B @ u
            u -= c @ B
            H[: j + 1, j] += c
        H[j + 1, j] = np.linalg.norm(u)
        V[j + 1] = u / H[j + 1, j]
    return V[:m], H[:m], beta, H[m, -1]


def advance(G, V, H, beta, sigma, steps, y):
    d = len(G)
    m = len(H)
    z = np.zeros(m)
    g = np.zeros(m)
    g[0] = beta
    eye = np.eye(m)
    for a, b in steps:
        h = (b - a) * 1.0e-12
        C = G / (h * sigma) - np.eye(d)
        L = np.kron(C, H) + np.eye(d * m)
        r = np.kron(G @ ((np.arange(d) + 1) / d), g + (H - eye) @ z)
        dz = np.linalg.solve(L, r).reshape(d, m)
        z1 = dz + z
        Y = y + y * (z1 @ V)
        yield a, b, Y
        z = z1[-1]


def diagnostic(A, v, Y, h):
    d = len(Y) - 1
    res = np.vstack(
        (d * (Y[1] - Y[0]), np.arange(1, d + 1)[:, None] * np.diff(Y, axis=0))
    )
    res[1:-1] += np.arange(d - 1, 0, -1)[:, None] * (Y[2:] - Y[1:-1])
    res -= h * v * (A @ Y.T).T
    return np.max(abs(res / Y))
