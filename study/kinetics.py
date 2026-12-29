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


def run(c, case, ref, hold=False):
    b, f = (3, 0.1) if case == 22 else (0, 0.2) if case == 34 else (case, 0.1)
    ramp = case >= 20
    if not ramp:
        c.set(b, f)
    y = c.init
    hist = [y]
    ts = [0.0]

    def step(t1):
        nonlocal y
        d = min(len(hist), 4)
        h = t1 - ts[-1]
        tau = (np.array([t1] + ts[::-1][:d]) - t1) / h
        w = np.linalg.solve(np.vander(tau, increasing=True).T, np.eye(d + 1)[1]) / h
        z = (-w[1:]) @ np.array(hist[::-1][:d])
        if ramp:
            c.set(b, f * max(0.0, min(t1, 2 - t1)))
        lu = shift(c, w[0])
        y = lu(z, y[: c.nx], atol=2e-12, rtol=1e-10)
        ts.append(t1)
        hist.append(y)
        if len(hist) > 4:
            hist.pop(0)
        return c.p @ y[: c.nx]

    for part in range(3 if hold else 2 if ramp else 1):
        if part > 0:
            hist = [y]
            if not ramp:
                c.set(b, 0.05 if part == 1 else 0)
        for end in (
            [0.0001, 0.001, 0.005, 0.025, 0.125, 0.25, 0.5, 0.75, 1.0]
            if part < 2
            else [0.001, 0.01, 0.1, 0.5, 1, 2, 4, 8]
        ):
            stop = part + end
            n = ref * (4 if end < 0.25 else 6 if part < 2 else 8)
            for ti in np.linspace(ts[-1], stop, n + 1)[1:]:
                p = step(ti)
            print(
                "P",
                case,
                ref,
                stop,
                p,
                round(time.monotonic() - t, 2),
                resource.getrusage(0).ru_maxrss,
                flush=True,
            )


if __name__ == "__main__":
    c = start(int(sys.argv[1]))
    for i in sys.argv[3:]:
        run(c, int(i), int(sys.argv[2]), int(i) >= 20)
