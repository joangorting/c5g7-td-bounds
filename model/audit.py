"""Reconstruct the checker input independently using the quarter-core pin table and JSON."""

import csv, json
import numpy as np
from pathlib import Path

import os
case=os.environ["CASE"]
family,i=int(case[2]),int(case[4])
groups=["1","3","4","134","1234"]
banks=groups[i-1] if family!=3 else ""
peak=[.1,.01,.1,i/20][family]
def require(test):
    if not test: raise ValueError("input mismatch")
spec = json.loads(Path("c5g7_benchmark_spec.json").read_text())
td = json.loads(Path("td.json").read_text())
nu = json.loads(Path("nu.json").read_text())
pins = {
    (int(z["px"]), int(z["py"])): z["material"]
    for z in csv.DictReader(open("c5g7_pin_map.csv"))
}
if not (len(pins) == 1056): raise ValueError("invalid input or numerical test")
reg = []
selected = []
coarse = set()
nprod = 0
for y in range(51):
    for x in range(51):
        if x < 34 and y < 34:
            key = ("uo2" if x // 17 == y // 17 else "mox") + "_assembly_17x17"
            m = spec[key][y % 17][x % 17]
            if m in "UMOX":
                if not (pins[x, y] == spec['symbol_map'][m]): raise ValueError("invalid input or numerical test")
            if m == "G" and str(1+x//17+2*(y//17)) in banks:
                selected.append(len(reg))
            reg.append(m)
            nprod += m in "UMOXF"
            if family==3: selected.append(len(reg))
        elif max(x, y) >= 37:
            tile = (x // 3, y // 3)
            if tile in coarse:
                continue
            coarse.add(tile)
        reg.append("W")
if not (len(reg) == 2670 and len(selected) == (1156 if family == 3 else 24 * len(banks)) and (nprod == 1060)): raise ValueError("invalid input or numerical test")
a = np.fromfile("input.dat", dtype="<f8")


def verify(data):
    global a
    z = np.asarray(data, dtype=float).ravel()
    if not (np.array_equal(a[:len(z)], z)): raise ValueError("invalid input or numerical test")
    a = a[len(z) :]


def mat(m):
    return spec["materials"][spec["symbol_map"][m]]


def delayed(m):
    if m in "GW":
        return np.zeros((7, 8))
    k = td["U" if m == "F" else m]
    return np.array(
        [[float(a) * float(b) for a, b in zip(row, k["beta"])] for row in k["delayed"]]
    )


verify([td[m]["speed"] for m in reg])
verify([mat(m)["sigma_f"] if m in "UMOX" else [0] * 7 for m in reg])
verify(
    [
        [float(x) * float(v) for x, v in zip(mat(m)["sigma_f"], nu[m])]
        if m in nu
        else [0] * 7
        for m in reg
    ]
)
verify(
    [
        np.array(mat(m)["chi"], float) - delayed(m).sum(1) if m in "UMOXF" else [0] * 7
        for m in reg
    ]
)
verify([delayed(m) for m in reg])
verify(td["U"]["decay"])
for f in [0,peak,peak/2]:
    for key in ["sigma_t", "sigma_s_from_to"]:
        z = np.array([mat(m)[key] for m in reg], float)
        if family==3: z[selected]*=1-f
        else: z[selected] += f * (np.array(td["R"][key], float) - z[selected])
        verify(z if z.ndim == 2 else z.transpose(0, 2, 1))
if not (len(a) == 0): raise ValueError("invalid input or numerical test")
print("PASS",case,"1056 labels, 1060 production disks, material coefficients")
