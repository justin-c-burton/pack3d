"""Independently check a pack3d output file.

usage:  python check_packing.py packing.txt [more files ...]

Recomputes, from the positions and radii in the file alone, everything pack3d reports:
the bonds and their overlaps, the contact numbers, the energy, the pressure, the
volume fraction and the largest force component, and compares them with the file.
Prints PASS or FAIL for each file; the exit code is 1 if any file fails.

Needs numpy; uses scipy (cKDTree) if available, otherwise checks all pairs (fine up to
a few thousand particles).
"""
import sys
import numpy as np

from compare_packings import read_packing


def touching_pairs(x, rad, box):
    """All pairs (i < j) whose spheres overlap, with their separation vectors."""
    rmax = rad.max()
    try:
        from scipy.spatial import cKDTree
        tree = cKDTree(np.mod(x + box / 2, box), boxsize=box)
        pairs = np.array(sorted(tree.query_pairs(2 * rmax)), dtype=int).reshape(-1, 2)
        i, j = pairs[:, 0], pairs[:, 1]
    except ImportError:
        i, j = np.triu_indices(len(rad), 1)
    d = x[i] - x[j]
    d -= box * np.round(d / box)                  # nearest periodic image
    r = np.sqrt((d * d).sum(axis=1))
    s = rad[i] + rad[j]
    keep = r < s
    return i[keep], j[keep], d[keep], r[keep], s[keep]


def check(fn):
    hdr, p, bonds = read_packing(fn)
    n = int(hdr['N'])
    box = float(hdr['box_length'])
    a = float(hdr['exponent'])
    x, rad, ncon_file = p[:, 1:4], p[:, 4], p[:, 5].astype(int)

    i, j, d, r, s = touching_pairs(x, rad, box)
    overlap = 1 - r / s
    fmag = overlap ** (a - 1) / s                 # |F| = (1 - r/s)^(a-1) / s
    fij = (fmag / r)[:, None] * d                 # force on i from j
    force = np.zeros_like(x)
    np.add.at(force, i, fij)
    np.subtract.at(force, j, fij)
    energy = (overlap ** a / a).sum()             # V = (1/a)(1 - r/s)^a
    pressure = (fmag * r).sum() / (3 * box ** 3)  # virial pressure
    phi = (4 / 3 * np.pi * rad ** 3).sum() / box ** 3
    ncon = np.bincount(np.r_[i, j], minlength=n)

    mine = {(a1, b1): o for a1, b1, o in zip(i + 1, j + 1, overlap)}
    theirs = {(int(a1), int(b1)): o for a1, b1, o in bonds}

    def rel(u, v):
        return abs(u - v) / max(abs(u), abs(v), 1e-300)

    tests = [
        ('number of particles', len(p) == n),
        ('all positions inside the box', bool(np.all(np.abs(x) <= box / 2))),
        ('volume fraction', rel(phi, float(hdr['phi'])) < 1e-12),
        ('bond list', set(mine) == set(theirs)),
        ('bond overlaps', set(mine) == set(theirs)
         and all(abs(mine[k] - theirs[k]) < 1e-12 for k in mine)),
        ('contact numbers', bool(np.array_equal(ncon, ncon_file))),
        ('contacts in header', int(hdr['contacts']) == len(theirs)),
        ('energy', rel(energy, float(hdr['energy'])) < 1e-10 if energy > 0
         else float(hdr['energy']) == 0),
        ('pressure', rel(pressure, float(hdr['pressure'])) < 1e-10 if pressure > 0
         else float(hdr['pressure']) == 0),
        ('largest force component', abs(np.abs(force).max() - float(hdr['max_force']))
         < 1e-3 * float(hdr['tol']) + 1e-15),
        ('converged below tol', (np.abs(force).max() < float(hdr['tol']))
         == (hdr['converged'] == '1')),
    ]
    ok = all(t for _, t in tests)
    print(f"{fn}: {'PASS' if ok else 'FAIL'}   (N={n}, method={hdr['method']}, "
          f"E/N={energy / n:.6e}, P={pressure:.6e}, max|F|={np.abs(force).max():.1e})")
    for name, t in tests:
        if not t:
            print(f"    failed: {name}")
    return ok


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    results = [check(fn) for fn in sys.argv[1:]]
    sys.exit(0 if all(results) else 1)
