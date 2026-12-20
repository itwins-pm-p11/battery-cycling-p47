"""Writes three SMALL synthetic files that mimic the MATLAB v7.3 (HDF5) layout the authors' notebooks read
(batch/{summary,cycles,cycle_life,policy_readable} as object-reference arrays).  They contain NO real data and exist
only to exercise severson_pipeline.py before spending cluster time.  Cell counts follow the authors' cleaning
(46/48/46 raw), so the split sizes can be checked against 41/43/40."""
import sys
from pathlib import Path

import h5py
import numpy as np

CONT_LEN = [662, 981, 1060, 208, 482]


def write(path, n, lens, seed, drop_end_hi=()):
    rng = np.random.default_rng(seed)
    with h5py.File(path, "w") as f:
        refs = f.create_group("#refs#")
        batch = f.create_group("batch")
        dt = h5py.ref_dtype
        S = batch.create_dataset("summary", (n, 1), dtype=dt)
        C = batch.create_dataset("cycles", (n, 1), dtype=dt)
        L = batch.create_dataset("cycle_life", (n, 1), dtype=dt)
        P = batch.create_dataset("policy_readable", (n, 1), dtype=dt)
        for i in range(n):
            life = lens[i]
            x = np.arange(1, life + 1)
            end_cap = 0.90 if i in drop_end_hi else 0.86
            qd = 1.1 - (1.1 - end_cap) * (x / life) ** 1.3 + rng.normal(0, 0.0005, life)
            g = refs.create_group(f"s{i}")
            for nm in ["IR", "QCharge", "Tavg", "Tmin", "Tmax", "chargetime"]:
                g.create_dataset(nm, data=rng.normal(size=(1, life)))
            g.create_dataset("QDischarge", data=qd.reshape(1, -1))
            g.create_dataset("cycle", data=(x + 1).astype(float).reshape(1, -1))
            S[i, 0] = g.ref
            cg = refs.create_group(f"c{i}")
            for nm in ["I", "Qc", "Qd", "T", "Tdlin", "V", "discharge_dQdV", "t"]:
                cg.create_dataset(nm, (life, 1), dtype=dt)
            ql = cg.create_dataset("Qdlin", (life, 1), dtype=dt)
            scale = 1.0 / np.log10(max(life, 50))
            for j in range(life):
                d = refs.create_dataset(f"q{i}_{j}", data=(1.1 - 0.001 * j * scale + 0.01 * rng.normal(size=1000) * scale).reshape(1, -1))
                ql[j, 0] = d.ref
            C[i, 0] = cg.ref
            d = refs.create_dataset(f"l{i}", data=np.array([[float(life)]]))
            L[i, 0] = d.ref
            pol = "3.6C(80%)-3.6C"
            d = refs.create_dataset(f"p{i}", data=np.array([[ord(ch), 0] for ch in pol], dtype=np.uint16).reshape(-1, 1))
            P[i, 0] = d.ref


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1)
    l1 = list(rng.integers(150, 260, 46)); l2 = list(rng.integers(150, 260, 48)); l3 = list(rng.integers(150, 260, 46))
    for k, L in enumerate(CONT_LEN): l2[[7, 8, 9, 15, 16][k]] = L
    write(out / "b1.mat", 46, l1, 11)
    write(out / "b2.mat", 48, l2, 12)
    write(out / "b3.mat", 46, l3, 13, drop_end_hi=(23, 32))
    print("ok")
