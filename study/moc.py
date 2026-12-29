from model import *
import ctypes as ct, sys
from scipy.sparse.linalg import gmres, LinearOperator

lib = ct.CDLL("./fine.dylib" if __import__("os").getenv("FINE") else "./sweep.dylib")
ptr = lambda a: ct.c_void_p(a.ctypes.data)


class Core:
    def __init__(self, m):
        a, b = np.zeros((2, 16000), np.int32)
        vol = np.zeros(16000)
        n = self.n = lib.setup(m, ptr(a), ptr(b), ptr(vol))
        self.mat = a[:n]
        self.bank = b[:n]
        self.vol = vol[:n]
        self.data()

    def data(self, tdprod=False):
        ms = "UMOXFGWR"

        def fetch(f):
            return np.array([f(m) for m in ms], float)

        def xs(k):
            return fetch(lambda m: (material(m) if m != "R" else td[m])[k])

        def prod(k):
            return fetch(lambda m: material(m)[k] if m in "UMOXF" else [0] * 7)

        self.st = xs("sigma_t")
        self.ss = xs("sigma_s_from_to").transpose(0, 2, 1).copy()
        self.ns = (
            prod("nu_sigma_f")
            if not tdprod
            else prod("sigma_f") * fetch(lambda m: nu.get(m, [0] * 7))
        )[self.mat]
        self.p = (prod("sigma_f")[self.mat] * (self.mat < 4)[:, None]).ravel()
        self.chi = prod("chi")[self.mat]
        self.vel = fetch(lambda m: td[m if m != "R" else "G"]["speed"])[self.mat]
        self.de = fetch(
            lambda m: (
                dt(td[m if m != "F" else "U"]["delayed"])
                * dt(td[m if m != "F" else "U"]["beta"])
                if m in "UMOXF"
                else np.zeros((7, 8))
            )
        )[self.mat]
        self.lam = dt(td["U"]["decay"])

    def set(self, b, f):
        s = self.st[self.mat]
        ss = self.ss[self.mat]
        if b:
            j = (self.mat == 5) & (self.bank == b)
            if not (j.sum() == 24): raise ValueError("invalid input or numerical test")
            for a, z in [(s, self.st), (ss, self.ss)]:
                a[j] += f * (z[7] - z[5])
        else:
            for a in [s, ss]:
                a[self.bank == -1] *= 1 - f
        self.s = s
        self.S = ss
        lib.prep(ptr(s))

    def K(self, Q):
        q = np.ascontiguousarray(Q / self.s)
        y = np.empty_like(q)
        lib.apply(ptr(q), ptr(y))
        return ((Q - y) / self.s).ravel()

    def src(self, x):
        return np.einsum("ij,ij->i", self.ns, x.reshape(-1, 7))

    def scat(self, x):
        return np.einsum("ijk,ik->ij", self.S, x.reshape(-1, 7))

    def eig(self, x=None, q=0.846, tol=2e-10):
        if x is None:
            x = np.ones(self.n * 7)
        x = x / (self.p @ x)
        for i in range(12):
            fx = self.K(self.chi * self.src(x)[:, None])
            r = self.K(self.scat(x)) + q * fx - x
            e = np.linalg.norm(r) / np.linalg.norm(x)
            print(i, 1 / q, e, round(time.monotonic() - t, 3), flush=True)
            if e < tol:
                return x, q

            def mv(y):
                return (
                    y
                    - self.K(self.scat(y) + self.chi * (q * self.src(y))[:, None])
                    + fx * (self.p @ y)
                )

            d, info = gmres(
                LinearOperator((len(x),) * 2, mv, dtype=float),
                r,
                rtol=min(0.025, max(0.00005, e * 0.2)),
                restart=100,
                maxiter=4,
            )
            if not (info == 0): raise ValueError("invalid input or numerical test")
            dq = -self.p @ d
            x += d + dq * x
            q += dq
        raise ValueError


t = time.monotonic()
if __name__ == "__main__":
    m = int(sys.argv[1])
    c = Core(m)
    c.set(0, 0)
    x, q = c.eig()
    np.savez("base%d.npz" % m, x=x, q=q)
    for b in [3, 4, 1]:
        c.set(b, 0.1)
        y, r = c.eig(x, q)
        print(
            "RESULT",
            m,
            b,
            1 / q,
            1 / r,
            (q - r) * 1e5,
            resource.getrusage(0).ru_maxrss,
            flush=True,
        )
