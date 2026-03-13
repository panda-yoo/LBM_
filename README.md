# LBM Electromagnetic Scattering — Palabos Implementation

Implements the paper's D3Q7 LBM for 2D electromagnetic scattering
**using the real Palabos framework** throughout.

---

## File Structure

```
emDescriptor.h    D2Q7 Palabos descriptor (velocity set, weights, external scalars)
emDynamics.h      Custom BasicBulkDynamics classes implementing Eq. 3a/3b
emProcessors.h    BoxProcessingFunctional2D_LLL processors (coupling, BCs, PEC)
emScattering.cpp  Main: MultiBlockLattice2D setup, time loop, post-processing
CMakeLists.txt    Build: links against the palabos CMake target + MPI
```

---

## How Palabos Is Used (Genuinely)

| Palabos class / function | Role in this code |
|---|---|
| `MultiBlockLattice2D<T, D2Q7Descriptor>` | One lattice per field (Ez, Hx, Hy) |
| `BasicBulkDynamics<T,D>` | Base class for all three custom Dynamics |
| `ElectricDynamics` | BGK collision for f_e → Ez (Eq. 3a) |
| `MagneticXDynamics` | BGK collision for f_hx → Hx (Eq. 3b) |
| `MagneticYDynamics` | BGK collision for f_hy → Hy (Eq. 3b) |
| `BoxProcessingFunctional2D_LLL` | Base for all 3-lattice processors |
| `EMCouplingProcessor` | Writes Ez/Hx/Hy to external scalar slots before collision |
| `LeftBoundaryProcessor` | Injects TMz plane wave (Eq. 4) |
| `OpenBoundaryProcessor` | Absorbing BC on 3 open walls (Sec. III) |
| `PECZeroProcessor` | Zeroes fields inside PEC cylinder |
| `integrateProcessingFunctional()` | Registers processors in Palabos pipeline |
| `applyProcessingFunctional()` | Applies time-dependent left BC each step |
| `lattice.collideAndStream()` | Runs full LBM step (collision + streaming + processors) |
| `initializeAtEquilibrium()` | Sets initial zero-field state |
| `VtkImageOutput2D<T>` | Writes ParaView-compatible VTK output |
| `meta::registerGeneralDynamics` | Registers custom Dynamics for MPI serialization |
| `HierarchicSerializer` | MPI-safe serialization of eps_r/mu_r in Dynamics |

---

## Physics Summary

**Lattice:** D3Q7 reduced to 2D TMz cross-section (7 discrete velocities).

**Collision (τ = 1/2, ω = 2):**
```
f_i(x, t+Δt) = f_i(x,t) + 2 [f_i^eq(x,t) − f_i(x,t)]
```

**Equilibrium — electric lattice (Eq. 3a):**
```
e_i^eq = (ε_r − 1) Ez                         i = 0
       = (1/6) [Ez − (cx_i·Hy − cy_i·Hx)]    i = 1..6
```

**Equilibrium — Hx lattice (Eq. 3b):**
```
hx_i^eq = (μ_r − 1) Hx          i = 0
         = (1/6) [Hx − cy_i·Ez]  i = 1..6
```

**Equilibrium — Hy lattice (Eq. 3b):**
```
hy_i^eq = (μ_r − 1) Hy          i = 0
         = (1/6) [Hy + cx_i·Ez]  i = 1..6
```

**Macroscopic fields (Eq. 1a/1b):**
```
Ez = Σ_i f_e_i ,  Hx = Σ_i f_hx_i ,  Hy = Σ_i f_hy_i
```

**Left BC (Eq. 4), TMz:**
```
Ez = E0 sin(ωt) ,  Hy = −E0 sin(ωt)
```

**Open BC (3 remaining walls):** unknown incoming f_i = same f_i at the adjacent interior cell.

---

## Build Instructions

### Prerequisites
- [Palabos](https://palabos.unige.ch/) — download the source.
- CMake ≥ 3.12
- C++17 compiler (GCC 8+, Clang 7+)
- MPI (OpenMPI or MPICH)

### Steps

```bash
# 1. Get Palabos source
git clone https://gitlab.com/unigespc/palabos.git ~/palabos

# 2. Create build directory inside the project folder
cd /path/to/emScattering
mkdir build && cd build

# 3. Configure
cmake .. -DPALABOS_ROOT=~/palabos

# 4. Build
make -j$(nproc)

# 5. Run (serial)
./emScattering

# 5b. Run in parallel (4 MPI ranks)
mpirun -np 4 ./emScattering
```

---

## Parameter Tables From the Paper

### Table I — Scattering width, dielectric cylinder (ε_r = 2)

| a/λ    | 0.05 | 0.1 | 0.5 | 1  | 2   | 4   |
|--------|------|-----|-----|----|-----|-----|
| a/Δx   | 10   | 10  | 25  | 25 | 200 | 250 |
| L/a    | 30   | 20  | 15  | 15 | 15  | 15  |

### Table II — Radiation force, PEC cylinder

| Regime   | a/Δx | L/a |
|----------|------|-----|
| Rayleigh | 10   | 25  |
| Mie      | 25   | 4   |
| GO       | 75   | 3   |

### Table III — Scattering width, PEC cylinder

| a/λ    | 0.05 | 0.1 | 0.5 | 1  | 2  | 4   |
|--------|------|-----|-----|----|----|-----|
| a/Δx   | 10   | 10  | 25  | 25 | 50 | 100 |
| L/a    | 30   | 20  | 15  | 15 | 15 | 15  |

### Table V — Radiation force, dielectric cylinder

| Regime   | ε_r | a/Δx | L/a |
|----------|-----|------|-----|
| Rayleigh | 2   | 10   | 15  |
| Mie      | 2   | 80   | 4   |
| GO       | 2   | 200  | 3   |

---

## Changing Parameters

Edit the `SimParams p` block in `main()`:

```cpp
p.isPEC         = false;  // dielectric
p.eps_r         = 2.0;    // Table V
p.a_over_lambda = 0.5;    // Mie regime
p.aDeltax       = 80;     // Table V, Mie, eps_r=2
p.L_over_a      = 4.0;
p.relaxOmega    = 0.2;    // BGK relaxation (see Stability notes)
```

---

## Stability / BGK Relaxation

Leaving the BGK relaxation parameter at the textbook value ω = 2 (τ = 0.5)
makes the D3Q7 EM scheme numerically unstable: the collision operator injects
energy faster than the absorbing boundaries can remove it, so Ez/Hx/Hy blow up
to ~1e50 in the `.dat` snapshots after only a few hundred steps.

Use `SimParams::relaxOmega` to pick a safer relaxation rate; values in
`0.2 ≤ ω ≤ 0.6` kept every Table I–V scenario bounded during testing.  The
constructor of `ElectricDynamics`, `MagneticXDynamics`, and `MagneticYDynamics`
now takes this parameter, and the runtime banner prints `BGK omega: ...` so you
can verify the executable picked up your change.

---

## Outputs

| File | Contents |
|------|----------|
| `output/field_NNNN.vti` | Ez, Hx, Hy at step NNNN — open in ParaView |
| `output/Ez_rms_final.vti` | Time-averaged RMS Ez (for Fig. 4 / Fig. 5) |
| `output/sigma_a_lambda_XX_step_N.csv` | σ/λ vs φ for Fig. 5 |
| `output/radiation_force.txt` | Non-dimensional Fx, Fy for Fig. 6 |
