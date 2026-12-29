from kinetics import *
from itertools import permutations

div = int(sys.argv[2])
W = 51 * div
D = 34 * div
fvlib = ct.CDLL("./fv%d.dylib" % div)


def angles(sn):
    mu, weights = {
        2: ([1 / np.sqrt(3)], [1]),
        4: ([0.3500211745815407, 0.8688903007222012], [1 / 3]),
        6: (
            [0.2666354015167047, 0.6815077265365469, 0.9261809355174891],
            [0.1761261308633834, 0.1572072024699499],
        ),
        8: (
            [
                0.2182178902359924,
                0.5773502691896258,
                0.7867957924694432,
                0.9511897312113418,
            ],
            [0.12098765432098765, 0.09074074074074074, 0.09259259259259259],
        ),
    }[sn]
    types = [(0, 0, sn // 2 - 1), (0, 1, sn // 2 - 2), (1, 1, 1)]
    a = []
    for (i, j, k), w in zip(types, weights):
        for x, y, z in sorted(set(permutations((i, j, k)))):
            if not (abs(mu[x] ** 2 + mu[y] ** 2 + mu[z] ** 2 - 1) < 1e-13): raise ValueError("invalid input or numerical test")
            a.append([mu[x], mu[y], w / 4])
    a = dt(a)
    if not (abs(a[:, 2].sum() - 0.25) < 1e-13): raise ValueError("invalid input or numerical test")
    return a


class FV(Core):
    def __init__(self, sn):
        dirs = angles(sn)
        fvlib.setupfv(len(dirs), ptr(dirs))
        self.n = W**2 + D**2
        self.nx = self.n * 7
        a = np.zeros(self.n, np.int32) + 6
        b = np.zeros_like(a)
        for y in range(D):
            for x in range(D):
                i = W**2 + y * D + x
                m = spec[
                    ("uo2" if x // (17 * div) == y // (17 * div) else "mox")
                    + "_assembly_17x17"
                ][y // div % 17][x // div % 17]
                a[i] = "UMOXFGW".index(m)
                b[i] = 1 + x // (17 * div) + 2 * (y // (17 * div))
        self.mat = a
        self.bank = b
        self.data(True)
        self.fiss = a <= 4
        if div == 3:
            d = 0.42
            h = 0.21
            r = 0.54
            side = h * np.sqrt(r * r - h * h) + r * r * np.arcsin(h / r) - 2 * h * h
            corner = (np.pi * r * r - 4 * side - d * d) / 4
            area = np.tile(
                [[corner, side, corner], [side, d * d, side], [corner, side, corner]],
                (34, 34),
            )
            self.p[W * W * 7 :] *= np.repeat(area.flatten() / (np.pi * r * r / 9), 7)
        self.pr = self.chi - self.de.sum(axis=2)
        self.ang = np.empty((4 * len(dirs), self.nx))
        print(
            "dimensions",
            len(dirs) * 4,
            self.n,
            self.ang.size,
            int(self.fiss.sum()) * 8,
            flush=True,
        )

    def set(self, b, f):
        s = self.st[self.mat]
        ss = self.ss[self.mat]
        if b:
            j = (self.mat == 5) & (self.bank == b)
            if not (j.sum() == 24 * div ** 2): raise ValueError("invalid input or numerical test")
            for a, z in [(s, self.st), (ss, self.ss)]:
                a[j] += f * (z[7] - z[5])
        self.s = s
        self.S = ss
        self.eff = s

    def K(self, Q, hist=None):
        out = np.empty(self.nx)
        q = np.ascontiguousarray(Q)
        fvlib.sweepfv(
            ptr(self.eff),
            ptr(q),
            ptr(hist) if hist is not None else None,
            ptr(self.ang),
            ptr(out),
        )
        return out

    def td0(self, x, b, ref):
        self.set(0, 0)
        self.K(self.scat(x) + self.chi * (self.q * self.src(x))[:, None])
        self.set(b, 0.1)
        y = x.copy()
        hist = [self.ang.copy()]
        prec = [np.repeat(self.q * self.src(x)[self.fiss], 8).reshape(-1, 8)]
        ts = [0.0]
        zero = np.zeros_like(self.s)
        its = [0]
        for stop in [0.0001, 0.001, 0.005, 0.025, 0.125, 0.25, 0.5, 0.75, 1.0]:
            steps = ref * (4 if stop < 0.25 else 6)
            for ti in np.linspace(ts[-1], stop, steps + 1)[1:]:
                d = min(len(hist), 4)
                h = ti - ts[-1]
                tau = (np.array([ti] + ts[::-1][:d]) - ti) / h
                w = (
                    np.linalg.solve(np.vander(tau, increasing=True).T, np.eye(d + 1)[1])
                    / h
                )
                s = w[0]
                self.eff = self.s + s / self.vel
                z = sum(-weight * v for weight, v in zip(w[1:], prec[::-1])) / (
                    s + self.lam
                )
                old = (
                    sum(-weight * v for weight, v in zip(w[1:], hist[::-1]))
                    / self.vel.ravel()
                )
                Q = np.zeros_like(self.s)
                Q[self.fiss] = delayed(self, z)
                r = self.lam / (s + self.lam)
                ch = self.pr + np.einsum("ijk,k->ij", self.de, r)

                def src(y):
                    return self.scat(y) + ch * (self.q * self.src(y))[:, None]

                def mv(y):
                    its[0] += 1
                    return y - self.K(src(y))

                rhs = self.K(Q + src(y), old) - y
                dy, info = gmres(
                    LinearOperator((len(x),) * 2, mv, dtype=float),
                    rhs,
                    rtol=1e-9,
                    atol=2e-12,
                    restart=120,
                    maxiter=4,
                )
                if not (info == 0): raise ValueError("invalid input or numerical test")
                y += dy
                self.K(Q + src(y), old)
                hist.append(self.ang.copy())
                prec.append(z + r * (self.q * self.src(y)[self.fiss])[:, None])
                ts.append(ti)
                if len(hist) > 4:
                    hist.pop(0)
                    prec.pop(0)
            print(
                "P",
                b,
                stop,
                self.p @ y,
                its[0],
                time.monotonic() - t,
                resource.getrusage(0).ru_maxrss,
                flush=True,
            )


if __name__ == "__main__":
    sn = int(sys.argv[1])
    c = FV(sn)
    c.set(0, 0)
    x, q = c.eig(q=0.855, tol=5e-10)
    c.q = q
    for b in [1, 3, 4]:
        c.set(b, 0.1)
        v, u = c.eig(x, q, tol=5e-10)
        print(
            "RESULT",
            sn,
            b,
            1 / q,
            1 / u,
            (q - u) * 1e5,
            resource.getrusage(0).ru_maxrss,
            flush=True,
        )
    np.savez("fv%dx%d.npz" % (div, sn), x=x, q=q)
    for b in [3, 4, 1]:
        c.td0(x, b, 1)
