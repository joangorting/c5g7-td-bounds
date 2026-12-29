from moc import *
from scipy.linalg import solve


def start(m):
    c = Core(m)
    c.data(True)
    c.set(0, 0)
    init = np.load("base%d.npz" % m)
    x, c.q = c.eig(init["x"], float(init["q"]), 1e-13)
    c.fiss = c.mat <= 4
    c.nx = len(x)
    c.pr = c.chi - c.de.sum(axis=2)
    if not (c.pr.min() >= 0 and np.all(c.lam > 0)): raise ValueError("invalid input or numerical test")
    c.init = np.r_[x, np.repeat(c.q * c.src(x)[c.fiss], 8)]
    return c


def delayed(c, z):
    return np.einsum("ijk,ik->ij", c.de[c.fiss], z)


def shift(c, s):
    a = s / (c.vel * c.s)
    r = c.lam / (s + c.lam)
    ch = c.pr + np.einsum("ijk,k->ij", c.de, r)
    D = (1 / (1 + a)).ravel()

    def mv(x):
        return x - D * c.K(c.scat(x) + ch * (c.q * c.src(x))[:, None])

    op = LinearOperator((c.nx,) * 2, mv, dtype=float)

    def lu(rhs, guess=None, atol=0.0, rtol=3e-13):
        y = rhs[c.nx :].reshape(-1, 8) / (s + c.lam)
        Q = np.zeros_like(c.s)
        Q[c.fiss] = delayed(c, y)
        b = D * (rhs[: c.nx] / (c.vel * c.s).ravel() + c.K(Q))
        if guess is not None:
            b -= mv(guess)
        if guess is None:
            scale = c.init[: c.nx] ** 0.7
            op2 = LinearOperator(op.shape, lambda v: mv(v * scale) / scale, dtype=float)
            x, info = gmres(op2, b / scale, restart=148, rtol=rtol, maxiter=2)
            x *= scale
        else:
            x, info = gmres(op, b, restart=120, rtol=rtol, atol=atol, maxiter=6)
            if info:
                raise ValueError(info)
        if guess is not None:
            x += guess
        return np.r_[x, (y + r * (c.q * c.src(x)[c.fiss])[:, None]).ravel()]

    return lu


def action(c, y):
    x = y[: c.nx]
    z = y[c.nx :].reshape(-1, 8)
    u = c.q * c.src(x)
    Q = c.scat(x) + c.pr * u[:, None]
    Q[c.fiss] += delayed(c, z)
    return np.r_[
        (c.vel * c.s).ravel() * (c.K(Q) - x), ((u[c.fiss, None] - z) * c.lam).ravel()
    ]


