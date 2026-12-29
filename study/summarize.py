"""Recompute gate statistics from original stdout and Darwin timing receipts."""

import csv, re
from pathlib import Path


banks = (1, 3, 4)
names = {1: "TD0-1", 3: "TD0-2", 4: "TD0-3", 22: "TD2-2", 34: "TD3-4"}


def lines(tag, prefix):
    return [
        l.split()
        for l in Path(tag + ".log").read_text().splitlines()
        if l.startswith(prefix)
    ]


def resources(tag):
    s = Path(tag + ".log").read_text()
    return [
        float(re.search(r"([\d.]+) real\s+", s)[1]),
        int(re.search(r"(\d+)  maximum resident", s)[1]),
    ]


def worths(tag):
    a = {int(l[2]): [float(v) for v in l[3:6]] for l in lines(tag, "RESULT")}
    for k0, k, rho in a.values():
        if not (abs(rho - 100000.0 * (1 / k0 - 1 / k)) < 1e-08): raise ValueError("invalid input or numerical test")
    return (
        [a[1][0]]
        + [x for i in banks for x in a[i][1:]]
        + [a[i][2] / a[1][2] for i in (3, 4)]
    )


def samples(tag):
    return {(int(l[1]), float(l[3])): float(l[4]) for l in lines(tag, "P ")}


def compare(a, b, i):
    keys = [k for k in a if k[0] == i]
    return max((abs(a[k] / b[k] - 1) * 100, k[1]) for k in keys)


fv = ["coarse2", "coarse8", "fv4", "fv6", "fv8", "fine4", "fine6", "fine8"]
M = ["m1", "m2", "m3", "m4"]
with open("static.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "model",
            "k0",
            "k1",
            "rho1_pcm",
            "k3",
            "rho3_pcm",
            "k4",
            "rho4_pcm",
            "rho3/rho1",
            "rho4/rho1",
        ]
    )
    d = {b: lines("fv0-" + str(b), str(b) + " ")[0] for b in (0, 1, 3, 4)}
    r = [float(d[i][3]) for i in banks]
    w.writerow(
        ["sparse_S2", d[0][2]]
        + [v for i in banks for v in d[i][2:4]]
        + [r[1] / r[0], r[2] / r[0]]
    )
    for tag in M + fv:
        w.writerow([tag] + worths(tag))
if not (abs(float(d[0][2]) - worths('coarse2')[0]) < 1e-09): raise ValueError("invalid input or numerical test")
with open("fv.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "model",
            "k0",
            "k1",
            "rho1_pcm",
            "k3",
            "rho3_pcm",
            "k4",
            "rho4_pcm",
            "rho3/rho1",
            "rho4/rho1",
            "TD0-1",
            "TD0-2",
            "TD0-3",
            "wall_s",
            "peak_bytes",
        ]
    )
    for tag in fv:
        p = {int(l[1]): float(l[3]) for l in lines(tag, "P ") if float(l[2]) == 1}
        w.writerow([tag] + worths(tag) + [p[j] for j in banks] + resources(tag))
        print(tag, *(round(p[j], 6) for j in banks), resources(tag))
tags = ["td1", "td2", "td3", "td4", "td1_double"]
s = [samples(tag) for tag in tags]
with open("refinement.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(["case", "time_s", "M1", "M2", "M3", "M4", "M1_twice_steps"])
    for i in names:
        for k in sorted(k for k in s[0] if k[0] == i):
            w.writerow([names[i], k[1]] + [a.get(k) for a in s])
        print(
            names[i],
            "time max % and t",
            compare(s[0], s[4], i),
            "M2 M3 max",
            compare(s[1], s[2], i),
        )
        if (i, 1) in s[3]:
            print(
                " 1s",
                [round(a[i, 1], 7) for a in s],
                "change %",
                100 * abs(s[2][i, 1] / s[3][i, 1] - 1),
            )
        if all(k in s[3] for k in s[0] if k[0] == i):
            print(" last max % and t", compare(s[2], s[3], i))
if not (all((set(a) == set(s[0]) and len(a) == 79 for a in s))): raise ValueError("invalid input or numerical test")
for i in names:
    if not (compare(s[2], s[3], i)[0] < 1): raise ValueError("invalid input or numerical test")
for tag in tags:
    print(tag, "elapsed and RSS", resources(tag))
for tag in M:
    if not (abs(worths(tag)[0] / 1.18655 - 1) < 0.005): raise ValueError("invalid input or numerical test")
for a in s:
    for i, ref in [(1, 0.114), (3, 0.50), (4, 0.63), (22, 0.52)]:
        if not (abs(a[i, 1] - ref) <= 0.02): raise ValueError("invalid input or numerical test")
