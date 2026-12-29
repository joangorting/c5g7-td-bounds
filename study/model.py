"""Untrusted proposal operator. Separate audited reconstruction in certify.py."""

import numpy as np, scipy.sparse as sp, json, time, resource
from scipy.sparse.linalg import splu

spec = json.load(open("c5g7_benchmark_spec.json"))
td = json.load(open("td.json"))
nu = json.load(open("nu.json"))
dt = lambda x: np.asarray(x, float)


def material(m):
    return spec["materials"][spec["symbol_map"][m]]


def cell(m):
    z = material(m) if m != "R" else td[m]
    v = np.tile(dt(td[m if m != "R" else "G"]["speed"]), 4)
    T = np.kron(np.full((4, 4), 0.25), dt(z["sigma_s_from_to"]).T) - np.diag(
        np.tile(dt(z["sigma_t"]), 4)
    )
    F = np.zeros_like(T)
    power = np.zeros(28)
    src = np.zeros(28)
    if m in "UMOXF":
        src = np.tile(dt(nu[m]) * dt(z["sigma_f"]), 4) / 4
        chi = dt(z["chi"])
        if m != "F":
            power = np.tile(dt(z["sigma_f"]), 4) / 4
        kinetics = td["U"] if m == "F" else td[m]
        delayed = dt(kinetics["delayed"]) * dt(kinetics["beta"])
        chi = chi - delayed.sum(axis=1)
        lam = dt(kinetics["decay"])
        T = np.block(
            [[T, np.tile(delayed, (4, 1))], [np.zeros((8, 28)), -np.diag(lam)]]
        )
        F = np.outer(np.r_[np.tile(chi, 4), lam], np.r_[src, np.zeros(8)])
        v = np.r_[v, np.ones(8)]
    return T, F, power, src, v


def critical_shift(init):
    """Newton correction to the first-source equation. For proposals only."""
    q = float(init["q"])
    u = cell("U")[3]

    def g(key):
        return u @ init[key][:28]

    return float(q + (1 - q * (g("x") + g("d"))) / (g("x") + q * g("w")))


def nd(x, y, w, h):
    """Nested dissection order for the 51 x 51 water cells after disk elimination."""
    if w * h == 0:
        return []
    if w == h == 1:
        return [y * 51 + x]
    if w >= h:
        m = w // 2
        return (
            nd(x, y, m, h)
            + nd(x + m + 1, y, w - m - 1, h)
            + [(y + i) * 51 + x + m for i in range(h)]
        )
    m = h // 2
    return (
        nd(x, y, w, m)
        + nd(x, y + m + 1, w, h - m - 1)
        + [(y + m) * 51 + x + i for i in range(w)]
    )


def build(banks=(1,)):
    disks = "".join(
        spec[("uo2" if x // 17 == y // 17 else "mox") + "_assembly_17x17"][y % 17][
            x % 17
        ]
        for y in range(34)
        for x in range(34)
    )
    cells = disks + "W" * 51**2
    C = {m: cell(m) for m in "UMOXFGWR"}
    offsets = np.cumsum([0] + [len(C[m][0]) for m in cells])
    n = int(offsets[-1])
    vel = np.empty(n)
    power = np.zeros(n)
    src = np.zeros(n)
    h = 1.26
    r = 0.54
    disk = np.pi * r * r
    water = h * h - disk
    L = 2 * r * np.sqrt(2 / 3)
    rows = []
    cols = []
    val = []
    fs = []
    ds = []

    def terms(i, j, c, f=0.0, d=0.0):
        rows.append(i)
        cols.append(j)
        val.append(c)
        fs.append(f)
        ds.append(d)

    for i, m in enumerate(cells):
        s = offsets[i]
        T, F, p, u, v = C[m]
        vel[s : offsets[i + 1]] = v
        power[s : s + 28] = p
        if i == 0:
            src[:28] = u
        D = np.zeros_like(T)
        if i < 1156:
            x = i % 34
            y = i // 34
            if m == "G" and 1 + x // 17 + 2 * (y // 17) in banks:
                D = C["R"][0] - T
            k = L / disk
            b = offsets[1156 + 51 * y + x]
            terms(s + np.arange(28), b + np.arange(28), np.full(28, k))
            T = T.copy()
            T[np.arange(28), np.arange(28)] -= k
        else:
            x = (i - 1156) % 51
            y = (i - 1156) // 51
            inside = x < 34 and y < 34
            if inside and banks == (0,):
                D = -T  # TD3 reduces zone-2 collisions only
            a = water if inside else h * h
            k = h / np.sqrt(3) / a
            T = T - np.eye(28) * (2 * k + (L / a if inside else 0))
            if inside:
                terms(
                    s + np.arange(28),
                    offsets[y * 34 + x] + np.arange(28),
                    np.full(28, L / a),
                )
            for j in range(4):
                for axis, loc, di in [(1, x, 1), (2, y, 51)]:
                    adv = 1 if j & axis else -1
                    if loc - adv >= 51:
                        continue
                    up = (
                        offsets[i - di * adv] + j * 7
                        if loc >= adv
                        else s + (j ^ axis) * 7
                    )
                    terms(s + j * 7 + np.arange(7), up + np.arange(7), np.full(7, k))
        r1, c1 = np.nonzero(abs(T) + abs(F) + abs(D))
        terms(s + r1, s + c1, T[r1, c1], F[r1, c1], D[r1, c1])
    ij = (np.concatenate(rows), np.concatenate(cols))

    def mat(a):
        A = sp.coo_matrix(
            (
                np.concatenate([np.broadcast_to(z, p.shape) for z, p in zip(a, rows)]),
                ij,
            ),
            shape=(n, n),
        ).tocsr()
        A.eliminate_zeros()
        return A

    return mat(val), mat(fs), mat(ds), vel, power, src, offsets


class LU:
    def __init__(self, B, offsets):
        self.perm = p = np.r_[
            np.arange(offsets[1156]),
            (
                offsets[1156] + np.array(nd(0, 0, 51, 51))[:, None] * 28 + np.arange(28)
            ).ravel(),
        ].astype(np.int32)
        self.inv = np.argsort(p)
        self.lu = splu(
            B[p, :][:, p].tocsc(),
            permc_spec="NATURAL",
            diag_pivot_thresh=0.0,
            options=dict(Equil=False),
        )

    def __call__(self, rhs):
        return self.lu.solve(rhs[self.perm])[self.inv]


if __name__ == "__main__":
    t = time.monotonic()
    T, F, D, v, p, u, o = build()
    print(T.shape, T.nnz, F.nnz, D.nnz, "setup", time.monotonic() - t)
    t = time.monotonic()
    A = -(T + 0.84 * F)
    lu = LU(A, o)
    print("fac", time.monotonic() - t, lu.lu.nnz, resource.getrusage(0).ru_maxrss)
    t = time.monotonic()
    for _ in range(10):
        x = lu(p)
    print(
        "solve", (time.monotonic() - t) / 10, np.max(abs(A @ x - p)), x.min(), x.max()
    )
