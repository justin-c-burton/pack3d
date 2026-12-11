"""Do two pack3d output files hold the same inherent state?

usage:  python compare_packings.py packing_a.txt packing_b.txt

Compares the particles that have at least 4 contacts in both packings (rattlers excluded:
their positions inside their cages are arbitrary), after removing a uniform shift (the
packing can move as a whole without any change in energy).
"""
import sys
import numpy as np


def read_packing(fn):
    hdr, lines = {}, open(fn).read().splitlines()
    k = 0
    while lines[k].startswith('#'):
        parts = lines[k][1:].split()
        if len(parts) == 2:
            hdr[parts[0]] = parts[1]
        k += 1
    n = int(lines[k].split()[1])
    p = np.array([l.split() for l in lines[k + 1:k + 1 + n]], float)
    k += 1 + n
    m = int(lines[k].split()[1])
    b = np.array([l.split() for l in lines[k + 1:k + 1 + m]], float).reshape(-1, 3)
    return hdr, p, b


if __name__ == '__main__':
    ha, pa, _ = read_packing(sys.argv[1])
    hb, pb, _ = read_packing(sys.argv[2])
    L = float(ha['box_length'])
    backbone = (pa[:, 5] >= 4) & (pb[:, 5] >= 4)
    d = pa[:, 1:4] - pb[:, 1:4]
    d -= L * np.round(d / L)                      # nearest periodic image
    d -= d[backbone].mean(axis=0)                 # remove a uniform shift
    shift = np.sqrt((d[backbone] ** 2).sum(axis=1)).max() / 2   # in small diameters
    ea, eb = float(ha['energy']), float(hb['energy'])
    same = shift < 1e-6
    print(f"energy  {ea:.15e}  vs  {eb:.15e}  (relative difference {abs(ea - eb) / ea:.1e})")
    print(f"largest backbone position difference: {shift:.1e} small-particle diameters")
    print("SAME inherent state" if same else "DIFFERENT minima")
