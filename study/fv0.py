from model import *
import sys

b = int(sys.argv[1])
T, F, D, v, p, u, o = build((b,))
A = T + (0.1 if b else 0) * D
shift = 0.86
lu = LU(-A - shift * F, o)
x = np.ones(len(p))
for j in range(120):
    y = lu(F @ x)
    r = np.max(y)
    z = y / r
    err = np.max(abs(x / z - 1))
    x = z
    if err < 1e-11:
        break
k = 1 / (shift + 1 / r)
print(
    b,
    j,
    k,
    1e5 * (1 / 1.153092267682947 - 1 / k),
    err,
    np.max(abs((A @ x + (F @ x) / k) / x)),
    resource.getrusage(0).ru_maxrss,
)
