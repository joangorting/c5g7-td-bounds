from kinetics import *

# All untrusted estimates and the binary data file defining the ODE coefficients.
c = start(1)
x = c.init[: c.nx]
q = c.q


def static(y, anchor=False):
    u = c.q * c.src(y)
    if anchor:
        u[0] = 0
    return y - c.K(c.scat(y) + c.chi * u[:, None])


def invert(mv, b):
    op = LinearOperator((len(x),) * 2, lambda w: mv(x * w) / x, dtype=float)
    y, flag = gmres(op, b / x, restart=200, rtol=3e-10, maxiter=4)
    print("linear", flag, np.max(abs((mv(x * y) - b) / x)), y.min(), y.max())
    return x * y


fx = c.K(c.chi * c.src(x)[:, None])
# seek (I-H)d = fx - a*x
v = invert(lambda w: static(w) + x * (c.p @ w), fx)
a = c.p @ v
print("a", a, "k", 1 / q, "q", q)
h = invert(lambda w: static(w, True), x)
delta = float(sys.argv[1]) if len(sys.argv) > 1 else 3e-12
anc = c.q * c.src(x)[0]
with open("start.dat", "wb") as f:
    np.array([q - delta, q + delta, anc], float).tofile(f)
    for u in [x - delta * v, x + delta * v, x - 2e-11 * h, x + 2e-11 * h, c.init]:
        u.tofile(f)
