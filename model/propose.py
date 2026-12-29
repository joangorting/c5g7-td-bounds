from cases import *
from kinetics import *
from basis import *
import struct, os


def run(m=30, grade=1.22, num=14):
    c = start(1)
    y = np.fromfile("start.dat",dtype="<f8")[-27170:]
    G = radau(5)[0]
    pipe = os.fdopen(3, "wb") if sys.argv[1] != "-" else None
    if pipe:
        pipe.write(y.tobytes())
    budget = k = 0
    for starttime, length, f in [(0, 1, 0.1), (1, 1, 0.05), (2, 8, 0)]:
        c.set(banks, f)

        class A:
            def __matmul__(self, y):
                if y.ndim == 1:
                    return action(c, y)
                return np.array([action(c, z) for z in y.T]).T

        aop = A()
        for steps in groups(length, (25 if length == 1 else 200) * 10**9, grade, num):
            h1 = (steps[0][1] - steps[0][0]) * 1.0e-12
            h2 = (steps[-1][1] - steps[-1][0]) * 1.0e-12
            sigma = 4.5 / math.sqrt(h1 * h2)
            lu = shift(c, sigma)
            V, H, beta, r = krylov(aop, lu, sigma, y, 1.0, m)
            worst = 0
            for a, b, Y in advance(G, V, H, beta, sigma, steps, y):
                if pipe:
                    pipe.write(struct.pack("=q", starttime * 10**12 + b))
                    pipe.write(Y.tobytes())
                if os.getenv("DIAG", "1") == "1":
                    e = diagnostic(aop, 1.0, np.vstack([y, Y]), (b - a) * 1e-12)
                    worst = max(worst, e)
                    budget += e
                y = Y[-1].copy()
                k += 1
            print(
                k,
                starttime + b * 1e-12,
                "power",
                c.p @ y[: c.nx],
                "err",
                worst,
                budget,
                "wall",
                round(time.monotonic() - t, 2),
                "rss",
                resource.getrusage(0).ru_maxrss,
                flush=True,
            )
    if pipe:
        pipe.close()


if __name__ == "__main__":
    run(*[type(v)(a) for a, v in zip(sys.argv[2:], [30, 1.22, 14])])
