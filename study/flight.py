from kinetics import *

fl = ct.CDLL("./flight.dylib")
c = start(1)
fl.flight()
x = c.init[: c.nx]
s0 = c.s
sc0 = c.scat(x)
q0 = sc0 + c.chi * (c.q * c.src(x))[:, None]


def power(b, tm, num, flight=True):
    c.set(b, 0.1)
    dq = c.scat(x) - sc0
    total = 0.0
    for j in range(num // 2):
        u = (j + 0.5) * 2 * np.pi / num
        cot = 1 / np.tan(0.6407 * u)
        z = num * (0.5017 * u * cot - 0.6122 + 0.2645j * u)
        dz = num * (0.5017 * (cot - 0.6407 * u * (1 + cot**2)) + 0.2645j)
        s = z / tm
        sa = np.ascontiguousarray(c.s + (s / c.vel if flight else 0j))
        rhs = np.zeros_like(x, complex)
        fl.prepare(*[ptr(a) for a in [sa, s0, c.s, q0, dq, rhs]])
        ch = c.pr + np.einsum("ijk,k->ij", c.de, c.lam / (s + c.lam))
        D = 1.0 if flight else (c.s / (c.s + s / c.vel)).ravel()

        def mv(y):
            Q = c.scat(y) + ch * (c.q * c.src(y))[:, None]
            q = np.ascontiguousarray(Q / sa)
            a = np.empty_like(q)
            fl.sweep(ptr(q), ptr(a))
            return y - D * ((Q - a) / sa).ravel()

        op = LinearOperator((c.nx,) * 2, mv, dtype=complex)
        y, info = gmres(op, D * rhs, restart=140, rtol=1e-11, maxiter=4)
        if not (info == 0): raise ValueError("invalid input or numerical test")
        total += (np.exp(z) * dz * (c.p @ y) / z).imag * 2 / num
    print(
        "P",
        b,
        tm,
        num,
        flight,
        1 + total,
        round(time.monotonic() - t, 3),
        resource.getrusage(0).ru_maxrss,
        flush=True,
    )


if __name__ == "__main__":
    for b in [3, 1, 4]:
        power(b, 1.0, 24)
    for tm in [1.0, 0.001, 0.0001]:
        for flight in [True, False]:
            power(3, tm, 16, flight)
    for flight in [True, False]:
        power(3, 0.001, 24, flight)
