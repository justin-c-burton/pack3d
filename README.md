# pack3d: soft-sphere packings in a periodic box

`pack3d` makes mechanically stable packings of soft spheres in three dimensions. It places
N spheres at random in a periodic cube at a chosen volume fraction, then takes them to the
nearest minimum of the potential energy, using either **FIRE** (fast) or **steepest
descent** (slow, but finds the inherent state of the random start). For each packing it
writes the particle positions and radii, the bond (contact) network, the energy, the
pressure and the time the minimization took.

The code is a single Fortran 2008 file with no dependencies. It was written by Justin
Burton (Physics, Emory University), building on his earlier `fire3D` code. The units
and default system follow J. C. Burton and S. R. Nagel, *Phys. Rev. E* **93**, 032905
(2016). It is released under the MIT license (see `LICENSE`); if you use it in published
work, please cite this repository and that paper.

**Contents**

1. [Files](#1-files)
2. [Quick start](#2-quick-start)
3. [Compiling](#3-compiling)
4. [Parameters](#4-parameters)
5. [Model and units](#5-model-and-units)
6. [Output file](#6-output-file)
7. [Reading the output (Python)](#7-reading-the-output-python)
8. [FIRE or steepest descent?](#8-fire-or-steepest-descent)
9. [Inherent states: how to be sure](#9-inherent-states-how-to-be-sure)
10. [Making many packings](#10-making-many-packings)
11. [Checking a build: reference values](#11-checking-a-build-reference-values)
12. [How the code works](#12-how-the-code-works)
13. [Limits and known behavior](#13-limits-and-known-behavior)
14. [Instructions for AI assistants](#14-instructions-for-ai-assistants)

---

## 1. Files

| File | What it is |
|---|---|
| `pack3d.f90` | The program (source code, fully commented). |
| `pack3d.exe` | Ready-to-run 64-bit Windows build of `pack3d.f90` (gfortran 13, `-O3 -static`; needs nothing else installed). |
| `check_packing.py` | Independently recomputes everything in an output file from the positions and radii and reports PASS or FAIL. |
| `compare_packings.py` | Tells whether two output files hold the same inherent state. Also contains `read_packing()`, a reader for the output format. |
| `README.md` | This file. |
| `LICENSE` | MIT license. |

The Python scripts need Python 3 with `numpy`. `check_packing.py` uses `scipy` when it is
installed (faster for large N) and works without it.

---

## 2. Quick start

On Windows you can use the included `pack3d.exe` directly (Windows may warn about an
unrecognized app the first time; choose "More info", then "Run anyway"). Otherwise,
compile the program first (Section 3; one command). Then, in the folder holding it:

```
./pack3d N=1000 phi=0.70 seed=1 method=fire
```

On Windows, run it as `pack3d.exe N=1000 phi=0.70 seed=1 method=fire` in a Command
Prompt, or as `.\pack3d.exe ...` in PowerShell. Examples in the rest of this file use the
Windows form `pack3d.exe`; on Mac and Linux write `./pack3d` instead.

This prints a short summary:

```
method fire  steps 5083  force evaluations 5085  converged T
energy/particle  8.65322E-05  pressure  2.69849E-04  max force  9.87E-14  time      0.444 s
wrote packing_fire_1.txt
```

and writes the packing to `packing_fire_1.txt`. For an inherent state, use
`method=sd` (Sections 8 and 9). To check any output file:

```
python check_packing.py packing_fire_1.txt
```

---

## 3. Compiling

Any Fortran 2008 compiler works. These commands were tested with gfortran 13.

| System | Install a compiler | Compile |
|---|---|---|
| Linux (Debian/Ubuntu) | `sudo apt install gfortran` | `gfortran -O3 pack3d.f90 -o pack3d` |
| macOS | `brew install gcc` (Homebrew) | `gfortran -O3 pack3d.f90 -o pack3d` |
| Windows | MSYS2 (msys2.org), then in its UCRT64 shell: `pacman -S mingw-w64-ucrt-x86_64-gcc-fortran` | `gfortran -O3 -static pack3d.f90 -o pack3d.exe` (in the UCRT64 shell) |

On Windows, `-static` makes `pack3d.exe` self-contained: it then runs from an ordinary
Command Prompt or PowerShell, and can be copied to other Windows computers.

Compiling also writes three small files, `rng.mod`, `packing.mod` and `minimizers.mod`.
They are only used during compilation and can be deleted.

**Use plain `-O3`.** Do not add `-march=native` or `-ffast-math`. They give no speed-up
here, and they change how floating-point results are rounded. Because the minimization is
chaotic (Section 8), a change in rounding sends FIRE, and steepest descent at loose
tolerance, to a different packing. With plain `-O3`, a given seed gives the same packing
on any x86-64 machine with the same compiler.

---

## 4. Parameters

Parameters are given as `key=value` on the command line, in any order. All are optional.
Keys are case-insensitive. An unknown key or a bad value stops the program with a
message and exit code 1.

| Parameter | Default | Meaning |
|---|---|---|
| `N` | `1000` | Number of particles. |
| `phi` | `0.70` | Volume fraction, φ = Σᵢ (4/3)π Rᵢ³ / L³ (overlaps counted twice, as usual). |
| `seed` | `1` | Random seed, an integer ≥ 0. A seed always gives the same starting positions, on every computer and compiler. |
| `method` | `fire` | `fire` = FIRE minimizer. `sd` = steepest descent (gradient flow). See Section 8. |
| `exponent` | `2.5` | Interaction exponent *a*: `2` = harmonic, `2.5` = Hertzian. Any value > 1 works; 2 and 2.5 are fastest. |
| `ratio` | `1.4` | Large radius / small radius. `ratio=1` gives a monodisperse system. |
| `fraclarge` | `0.5` | Fraction of particles that are large. |
| `tol` | `1e-13` | Stop when every force component is smaller than `tol`, in units of ε/σ. |
| `sdtol` | `1e-12` | Steepest descent only: largest allowed position error per step, in units of σ. Controls how faithfully the gradient flow is followed (Section 9). |
| `maxsteps` | `0` | Give up after this many steps. `0` means 10⁷ for FIRE and 10⁸ for steepest descent. |
| `out` | `packing_<method>_<seed>.txt` | Output file name. |

Example, a harmonic monodisperse packing at φ = 0.66 written to `mono.txt`:

```
pack3d.exe N=2000 phi=0.66 exponent=2 ratio=1 seed=7 out=mono.txt
```

The small particles are particles 1 to N − round(fraclarge·N); the large ones come after
them. Their positions are random, so this ordering carries no spatial information.

---

## 5. Model and units

### The potential

Two spheres i and j with radii Rᵢ and Rⱼ, contact distance sᵢⱼ = Rᵢ + Rⱼ and center
distance rᵢⱼ interact only when they overlap (rᵢⱼ < sᵢⱼ):

$$V(r_{ij}) = \frac{\epsilon}{a}\left(1 - \frac{r_{ij}}{s_{ij}}\right)^{a}, \qquad r_{ij} < s_{ij},$$

and V = 0 otherwise. With *a* = 5/2 this is Eq. (1) of Burton and Nagel (2016). The
magnitude of the repulsive force between them is

$$F_{ij} = -\frac{dV}{dr_{ij}} = \frac{\epsilon}{s_{ij}}\left(1 - \frac{r_{ij}}{s_{ij}}\right)^{a-1}.$$

Interactions are pairwise and purely repulsive, with no friction.

### Units

| Quantity | Unit | Notes |
|---|---|---|
| Length (positions, radii, box length L) | **σ** | σ = radius of the **small** particles. Small radius = 1, large radius = `ratio`. |
| Energy | **ε** | The pair energy scale in V above. |
| Pressure | **ε/σ³** | Energy per volume. |
| Force | **ε/σ** | Used by `tol` and `max_force`. |
| Overlap | dimensionless | 1 − rᵢⱼ/sᵢⱼ. |
| Volume fraction φ | dimensionless | |
| `model_time`, FIRE | √(m σ²/ε) | m = particle mass (all equal). This is FIRE's fictitious time, not a physical time. |
| `model_time`, steepest descent | ζ σ²/ε | ζ = friction coefficient in ζ dx/dt = F. This is the time of the gradient flow. |
| `wall_time_seconds` | seconds | Real (clock) time of the minimization only, not setup or file writing. |

### Energy and pressure, exactly as computed

- **Energy:** E = Σ over bonds of (1/*a*)(1 − rᵢⱼ/sᵢⱼ)^*a*, in units of ε.
  `energy_per_particle` is E/N, with N counting every particle, rattlers included.
- **Pressure:** the virial pressure at zero temperature,

  $$P = \frac{1}{3V}\sum_{\text{bonds}} r_{ij}\,F_{ij},$$

  with V = L³ the box volume (in σ³) and Fᵢⱼ the force magnitude above. Units: ε/σ³.
  There is no kinetic term, because the particles are at rest.

### Converting to other conventions

| If you want... | Energy | Pressure | Force | Lengths |
|---|---|---|---|---|
| pack3d units (above) | E | P | F | x |
| lengths in units of the **small diameter** d = 2σ | E | 8 P (in ε/d³) | 2 F (in ε/d) | x/2 |
| the potential written V = ε′(1 − r/s)^*a* (no 1/*a*) | *a*·E (in ε′) | *a*·P (in ε′/σ³) | *a*·F | x |
| SI units, given ε in joules and σ in meters | E·ε (J) | P·ε/σ³ (Pa) | F·ε/σ (N) | x·σ (m) |

For the small-diameter convention, `model_time` becomes t/2 (FIRE) or t/4 (steepest
descent).

---

## 6. Output file

Plain text in three parts. Real numbers are written with 17 significant digits.

**1. Header**: lines starting with `#`, each holding a name and a value:

| Name | Meaning |
|---|---|
| `N` | Number of particles. |
| `phi` | Volume fraction. |
| `box_length` | L, the side of the cubic box, in σ. The box runs from −L/2 to L/2 in x, y and z, and is periodic in all three. |
| `seed`, `method`, `exponent`, `ratio`, `fraclarge` | The parameters used. |
| `energy` | Total energy E, in ε. |
| `energy_per_particle` | E/N, in ε. |
| `pressure` | Virial pressure P, in ε/σ³. |
| `max_force` | Largest force component at the end, in ε/σ. |
| `converged` | 1 if `max_force` < `tol`, else 0. **Check this.** |
| `steps` | Minimizer steps taken. |
| `force_evaluations` | Number of force calculations (steepest descent makes about 7 per step). |
| `list_rebuilds` | Number of neighbor-list rebuilds (diagnostic). |
| `wall_time_seconds` | Clock time of the minimization, in seconds. |
| `model_time` | Integrated minimizer time (units in Section 5). |
| `sdtol` | Steepest descent only: the step tolerance used, in σ. |
| `tol` | The force tolerance used, in ε/σ. |
| `contacts` | Number of bonds. |

**2. Particles**: a line `PARTICLES N`, then one line per particle:

```
index   x   y   z   radius   number_of_contacts
```

Positions and radii are in σ. Indices run from 1 to N in the order the particles were
created (small particles first).

**3. Bonds**: a line `BONDS M`, then one line per pair of touching particles, with i < j,
sorted by i and then j:

```
i   j   overlap
```

where overlap = 1 − rᵢⱼ/(Rᵢ + Rⱼ) > 0. These are exactly the pairs that exert a force on
each other, so this is the contact network. Particles are not listed as bonded to
themselves, and pairs that are close but not touching are not bonds.

Example (from `pack3d N=1000 phi=0.70 seed=7`, shortened; long lines cut):

```
# pack3d output. Units: length sigma (small radius), energy epsilon, pressure epsilon/sigma^3
# N 1000
# phi  6.9999999999999996E-001
# box_length  2.2375125052693065E+001
...
# energy  9.1747485334523787E-002
# energy_per_particle  9.1747485334523792E-005
# pressure  2.8084550853084444E-004
...
PARTICLES 1000
1  3.5843493379942797E+000  1.0937765101262615E+001 -6.6960687153915819E+000  1.0000000000000000E+000 8
...
BONDS 3934
1 36  1.3667054315458227E-003
...
```

**Rattlers** are particles with fewer than 4 contacts (often 0). They carry no stress and
can sit anywhere inside their cage. Most analyses (contact number Z, the Hessian, normal
modes) remove them, and in 3D the removal should be repeated, since removing one rattler
can turn a neighbor into a rattler.

---

## 7. Reading the output (Python)

`compare_packings.py` contains a reader. Put your script in the same folder:

```python
import numpy as np
from compare_packings import read_packing

hdr, particles, bonds = read_packing('packing_sd_1.txt')

N      = int(hdr['N'])
L      = float(hdr['box_length'])          # sigma
E      = float(hdr['energy'])              # epsilon
P      = float(hdr['pressure'])            # epsilon / sigma^3
x      = particles[:, 1:4]                 # positions, sigma, in [-L/2, L/2)
radius = particles[:, 4]                   # sigma
z      = particles[:, 5].astype(int)       # contacts per particle
i      = bonds[:, 0].astype(int) - 1       # 0-based particle indices of each bond
j      = bonds[:, 1].astype(int) - 1
overlap = bonds[:, 2]

# connectivity (adjacency) matrix, N x N, symmetric, 1 where two particles touch
from scipy.sparse import coo_matrix
A = coo_matrix((np.ones(len(i)), (i, j)), shape=(N, N))
A = (A + A.T).tocsr()

# separation vectors with the periodic boundary (nearest image)
d = x[i] - x[j]
d -= L * np.round(d / L)
```

To check that a file is internally consistent:

```
python check_packing.py packing_sd_1.txt
```

It recomputes the bonds, overlaps, contact numbers, energy, pressure, volume fraction and
forces from the positions and radii alone, prints PASS or FAIL for each file, and returns
exit code 1 if any file fails. It accepts several files at once.

---

## 8. FIRE or steepest descent?

Both methods stop at a local minimum of the energy with all forces below `tol`. They
differ in which minimum they find.

**Steepest descent (`method=sd`)** follows the gradient flow ζ dx/dt = F from the random
start until the forces vanish. The minimum it reaches is, by definition, the **inherent
state** of the starting configuration: the minimum whose basin of attraction contains it.
Use it when the identity of the minimum matters, for example in studies of inherent
states, basins or energy-landscape statistics.

**FIRE (`method=fire`)** is a damped dynamics with inertia (Bitzek et al., *Phys. Rev.
Lett.* **97**, 170201, 2006, with the FIRE 2.0 safeguards of Guénolé et al., *Comput.
Mater. Sci.* **175**, 109584, 2020). Its momentum carries it over saddles, so it usually
ends in a different minimum from the inherent state. Its packings are equally valid
mechanically stable packings, and their statistics are well defined. Use it when you need
many packings and do not need the inherent state of each start.

Speed on one core (N = 1000, φ = 0.70, Hertzian, default tolerances; times depend on the
computer):

| | FIRE | Steepest descent |
|---|---|---|
| Steps | about 5,000 | about 180,000 |
| Force evaluations | about 5,000 | about 1.3 million |
| Clock time | about 0.5 s | about 70 s |

Steepest descent is slow by nature. Its stable step size is set by the stiffest vibrational
mode, while the time it needs to settle is set by the softest one, so its number of steps
grows with their ratio. Jammed packings have very soft modes. FIRE's momentum makes its
cost grow only about as the square root of that ratio.

**The minimization is chaotic.** It is deterministic: the same input and the same build
give exactly the same output. But a change in the 16th digit of a starting coordinate, or
in how a build rounds, can send it to a different minimum. FIRE packings therefore differ
between different codes or builds, and only their statistics are reproducible. Converged
steepest-descent results (Section 9) do not have this problem.

---

## 9. Inherent states: how to be sure

Steepest descent is integrated with an adaptive fifth-order Runge–Kutta method
(Dormand–Prince 5(4)). Each step is shortened until its estimated error in particle
position is below `sdtol` (in σ). The path from a random start passes close to many
saddle points, and a small error near a saddle can push the path into a neighboring basin.
So **the minimum found can depend on `sdtol`**. When it no longer changes as `sdtol` is
made smaller, the inherent state has been found.

Tests at φ = 0.70, Hertzian, 50:50 mixture with ratio 1.4:

| N | Result |
|---|---|
| 100 | `sdtol` = 10⁻⁶, 10⁻⁸ and 10⁻¹⁰ all gave the same minimum as an independent stiff (implicit) integration of the gradient flow in 5 of 5 starts, matching to better than 10⁻⁹ particle diameters. FIRE gave a different minimum in all 5. |
| 1000 | The minimum kept changing down to `sdtol` = 10⁻¹⁰ to 10⁻¹¹, then stayed the same (10⁻¹¹, 10⁻¹² and 10⁻¹³ agreed) in all 4 starts checked. |

The default `sdtol` = 10⁻¹² is therefore converged at N = 1000 in the cases tested.
Larger systems need smaller `sdtol`, because the number of saddles along the path grows
with N. Values below about 10⁻¹³ run into rounding error and should not be used. This
matches a 2025 study that found the step size needed to reach the true inherent state
shrinks rapidly with N (arXiv:2508.09284).

**Recommended check**, especially for N > 1000, a different φ or a different potential:
run some seeds a second time with `sdtol` ten times smaller and compare.

```
pack3d.exe N=1000 phi=0.70 seed=5 method=sd sdtol=1e-12 out=a.txt
pack3d.exe N=1000 phi=0.70 seed=5 method=sd sdtol=1e-13 out=b.txt
python compare_packings.py a.txt b.txt
```

`compare_packings.py` prints `SAME inherent state` or `DIFFERENT minima`. It compares only
particles with at least 4 contacts in both packings, after removing a uniform shift:

- **Rattlers** end up wherever the path leaves them inside their cages, so their
  positions differ between runs that found the same inherent state.
- **A uniform shift** of all particles costs no energy. Steepest descent conserves the
  center of mass exactly, so when rattlers end up in different places, the rest of the
  packing shifts very slightly (about 10⁻⁶ diameters) to compensate.

The same applies whenever you compare inherent states yourself: ignore rattlers, and
remove the average displacement first.

---

## 10. Making many packings

Each run makes one packing. Use different seeds for independent packings.

**Windows Command Prompt**, 100 packings one after another:

```
for /L %s in (1,1,100) do pack3d.exe N=1000 phi=0.70 seed=%s method=sd
```

(In a `.bat` file, write `%%s` instead of `%s`.)

**PowerShell:**

```
1..100 | ForEach-Object { .\pack3d.exe N=1000 phi=0.70 seed=$_ method=sd }
```

**Several at once.** Each packing uses one CPU core, so run one per core. This Python
script works on any system (set `exe` to `'pack3d.exe'` on Windows):

```python
# run_many.py: make packings for seeds 1..100, one per CPU core
import subprocess
from concurrent.futures import ThreadPoolExecutor
import os

exe = './pack3d'                      # 'pack3d.exe' on Windows
seeds = range(1, 101)

def run(seed):
    subprocess.run([exe, 'N=1000', 'phi=0.70', f'seed={seed}', 'method=sd',
                    f'out=packing_sd_{seed}.txt'], check=True, capture_output=True)
    return seed

with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
    for seed in pool.map(run, seeds):
        print('done', seed)
```

On Linux or macOS, `xargs` does the same:

```
seq 1 100 | xargs -P 8 -I{} ./pack3d N=1000 phi=0.70 seed={} method=sd
```

Afterwards, check them all at once:

```
python check_packing.py packing_sd_*.txt
```

Also check the `converged` line in each header. A run that hits `maxsteps` still writes
its file, with `converged 0`, and prints a warning.

---

## 11. Checking a build: reference values

These were produced with gfortran 13, `-O3`, on 64-bit Linux (x86-64), for
`N=1000 phi=0.70 seed=1` with all other parameters at their defaults:

| Quantity | `method=fire` | `method=sd` |
|---|---|---|
| steps | 5083 | 179862 |
| energy_per_particle (ε) | 8.6532186967842729E-05 | 8.5288873312980065E-05 |
| pressure (ε/σ³) | 2.6984901029863148E-04 | 2.6692336766530669E-04 |
| contacts | 3902 | 3886 |
| particles with < 4 contacts | 1 | 2 |

How to use them:

- A build of the same source with gfortran and `-O3` on an x86-64 computer should match
  these exactly.
- Another compiler, other flags or another processor may round differently. Then the
  **FIRE** result will usually be a different (equally valid) packing. The
  **steepest-descent** result should still be the same inherent state: check with
  `compare_packings.py`, since the last digits of the energy can differ slightly.
- In every case, `check_packing.py` should report PASS.

---

## 12. How the code works

All of this is commented in detail in `pack3d.f90`.

- **Units inside the code.** The program works in a box of side 1 and converts to σ units
  only when writing the output.
- **Random start.** L'Ecuyer's MRG32k3a generator, written in exact double-precision
  arithmetic so that results do not depend on the compiler. The positions are drawn
  uniformly in the box, particle by particle (x, then y, then z).
- **Neighbor list.** A Verlet list holds every pair closer than Rᵢ + Rⱼ + skin, with skin
  = half the small radius. It is built using cells of side at least 2·R_max + skin
  (so all neighbors lie in the 27 surrounding cells), and rebuilt when any particle has
  moved far enough that a pair could have been missed. Particles are sorted by cell at
  each rebuild for speed. Very small boxes (fewer than 3 cells per side) check all pairs
  instead.
- **Forces.** Each pair is computed once and applied to both particles (Newton's third
  law).
- **FIRE.** Velocity Verlet steps; after each half step the velocity is turned partly
  toward the force direction; the time step grows while the power F·v stays positive,
  and when it turns negative the system backs up half a step, stops, and the time step
  shrinks.
- **Steepest descent.** Dormand–Prince 5(4) with step-size control. A step is accepted
  when its error estimate is below the smaller of `sdtol` and 0.1 times the step length.
  The second condition matters only near the minimum: without it the step size settles at
  the stability limit, where the stiffest modes stop decaying and the forces stall.
- **Final measurements.** The neighbor list is rebuilt from scratch before the energy,
  pressure and bonds are computed, so they do not depend on the minimizer's list.

---

## 13. Limits and known behavior

- **Below jamming.** If φ is below the jamming point (about 0.64 to 0.65 for this
  mixture), the spheres can all separate. The result then has energy 0, pressure 0 and no
  bonds. This is correct.
- **Close to jamming.** Both methods slow down as φ approaches the jamming point from
  above, because the softest modes become softer. Steepest descent slows the most.
- **Rattlers** are included in the output and in N (Section 6).
- **No time limit.** Long steepest-descent runs at large N give no progress output; only
  the final summary is printed.
- **Memory** is about 200 bytes per particle plus the neighbor list, so it is not a limit
  in practice. Run time is.
- **Not included:** friction, polydispersity other than two sizes, boxes that are not
  cubic, shear, or a target pressure instead of a target φ.

---

## 14. Instructions for AI assistants

This section is for an AI assistant (for example Claude, ChatGPT or Copilot) asked to use,
modify or extend this code. Human users can skip it. To have an assistant load these rules
automatically, copy this file to `CLAUDE.md` or `AGENTS.md` in the same folder.

### What the user expects

- Packings that are mechanically stable minima of the potential in Section 5, with output
  in the units and format of Sections 5 and 6.
- When they ask for inherent states: steepest descent with a tolerance shown to be
  converged (Section 9), never FIRE.

### Building and running

- Build: `gfortran -O3 pack3d.f90 -o pack3d`. For a Windows binary from Linux:
  `x86_64-w64-mingw32-gfortran -O3 -static pack3d.f90 -o pack3d.exe`.
- The repository includes `pack3d.exe`. Whenever `pack3d.f90` changes, rebuild it with
  `-O3 -static` and commit it with the source, so the two always match.
- Before reporting any change as done, also build with
  `gfortran -std=f2008 -pedantic -Wall -Wextra -O0 -g -fcheck=all` and run a small case
  (N ≈ 100) with both methods. There must be no warnings and no runtime errors.

### Verifying a change (do all of these)

1. Run `check_packing.py` on outputs from both methods, at least one harmonic
   (`exponent=2`) and one Hertzian case, and one case below jamming (φ = 0.55). All must
   PASS.
2. If the change should not alter results (refactoring, speed), reproduce the reference
   values of Section 11 **exactly**, for both methods.
3. If the change alters the minimizers, check steepest descent against an independent
   reference at small N (N ≈ 100): integrate ζ dx/dt = F with a stiff implicit solver
   (for example `scipy.integrate.solve_ivp` with `method='Radau'`, the analytic Hessian
   as the Jacobian, rtol = 1e-10), finish with Newton steps, and confirm with
   `compare_packings.py` that the minimum is the same for several seeds.
4. If the change alters FIRE, results will change packing by packing. Compare
   statistics instead: the mean energy, pressure and contact number over many seeds
   (hundreds, with standard errors) must agree with the old code within errors.
5. Report timings as the mean over several seeds, never from one run: the number of
   steps varies a lot from seed to seed.

### Do not change without telling the user

- **The output format, units and conventions** (Sections 5 and 6): σ = small radius,
  V = (ε/a)(1 − r/s)^a, virial pressure, 1-based indices in creation order, box from
  −L/2 to L/2. Other people's analysis scripts depend on them.
- **The random number generator and how the seed sets it.** Changing either changes
  every packing for every seed.
- **The compiler flags.** No `-march=native` or `-ffast-math` (Section 3).
- **The steepest-descent defaults** (`sdtol` = 1e-12 and the relative error bound of 0.1
  in `run_sd`). Loosening them makes steepest descent find the wrong minimum at N = 1000.
- **The neighbor-list safety rules:** cells at least 2·R_max + skin wide; rebuild at
  skin/2 (FIRE) or skin/4 (steepest descent); steepest-descent stages kept within skin/2
  of the last rebuild. Breaking these makes forces silently miss contacts.

### Things that are easy to get wrong

- **Comparing minima.** Never compare particle by particle without first removing
  rattlers (fewer than 4 contacts) and the mean displacement, and without wrapping
  differences to the nearest periodic image. Use `compare_packings.py`.
- **Equal energies.** Two different minima can have energies within 1%, so do not use
  rounded energies to decide whether two minima are the same.
- **Chaos.** Any change in the order of floating-point operations changes FIRE packings
  and loosely converged steepest-descent packings. That is expected and is not a bug.
- **Units.** The program works internally in a box of side 1. Every quantity written to
  the file must be converted to σ units (lengths divided by σ, pressure multiplied by
  σ³, forces multiplied by σ, FIRE time divided by σ, steepest-descent time divided by
  σ², with σ in box units). The energy needs no conversion.
- **Steepest-descent stalls.** If a modified steepest descent stops making progress with
  the force stuck around 10⁻⁷ to 10⁻⁸, the step size has probably settled at the
  stability limit. The relative error bound in `run_sd` exists to prevent this.

### Code layout (`pack3d.f90`)

| Part | Contents |
|---|---|
| module `rng` | MRG32k3a random numbers: `rng_seed`, `rng_uniform`. |
| module `packing` | Particle arrays; cells (`setup_cells`, `sort_into_cells`); neighbor list (`build_list`, `list_is_stale`); `compute_forces`, `pair_factor`. |
| module `minimizers` | `run_fire` and `run_sd`. |
| program `pack3d` | Argument parsing (`read_arguments`), the random start, timing, unit conversion and `write_output`. |

Style: Fortran 2008, free form, `implicit none`, double precision (`real64`). Every
routine starts with a comment block saying what it does and why. Keep comments in that
style, explain any non-obvious choice where it is made, and update this README when
behavior or output changes.
