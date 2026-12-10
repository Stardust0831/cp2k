# Quickstep benchmarks for Ag and CsPbI3

These periodic PBE energy and force calculations compare real and complex diagonalization in
metallic silver and two SCF methods on the same CsPbI3 geometry. The silver inputs use Fermi-Dirac
smearing at 300 K. All four inputs use a 400 Ry cutoff and a 55 Ry relative cutoff.

| Input | Brillouin zone sampling | SCF method | CPU reference energy (Ha) |
| --- | --- | --- | ---: |
| [Ag500-Gamma.inp](QS_diag/Ag500-Gamma.inp) | Gamma | Diagonalization | -18513.807620374 |
| [Ag192-k222.inp](QS_kp/Ag192-k222.inp) | 2 × 2 × 2 Monkhorst-Pack | Complex diagonalization | -7109.447244596 |
| [CsPbI3-500-diag.inp](QS_diag/CsPbI3-500-diag.inp) | Gamma | Diagonalization | -5830.123627476 |
| [CsPbI3-500-OT.inp](QS/CsPbI3-500-OT.inp) | Gamma | Orbital transformation (OT) | -5830.123624221 |

The energies are the final `ENERGY| Total FORCE_EVAL` values from CP2K 2026.2 development runs.
The three diagonalization cases converged in 10, 10 and 11 SCF steps, respectively. OT took 40
inner steps across two outer iterations.

## Running the inputs

Run each input from its own directory so the CsPbI3 inputs can read their shared coordinates. The inputs read
`BASIS_MOLOPT` and `POTENTIAL` from CP2K's data directory. To use the data supplied with the
source tree and the original parallel layout, run, for example,

```shell
cd benchmarks/QS_diag  # from the repository root
export CP2K_DATA_DIR="$(cd ../../data && pwd)"
export OMP_NUM_THREADS=4
mpiexec -n 4 cp2k.psmp -i Ag500-Gamma.inp -o Ag500-Gamma.out
```

The reference runs used a CPU build with ScaLAPACK. The inputs leave the library choice at the
build default. To reproduce the CPU configuration with a CPU build that also has ELPA, set
`PREFERRED_DIAG_LIBRARY ScaLAPACK` in `&GLOBAL`.

## GPU configurations

The measured GPU configurations both set `BACKEND GPU` in `&GLOBAL / &GRID`. With a build that
supports the chosen backend, add this block inside `&GLOBAL`.

```text
&GRID
  BACKEND GPU
&END GRID
```

For NVIDIA GPU ELPA, also add these lines inside `&GLOBAL`.

```text
PREFERRED_DIAG_LIBRARY ELPA
ELPA_KERNEL NVIDIA_GPU
ELPA_COMPLEX_KERNEL NVIDIA_GPU
ELPA_PRINT TRUE
```

For cuSOLVERMp, set `PREFERRED_DIAG_LIBRARY CUSOLVER` in `&GLOBAL`. For the three diagonalization
inputs, also set `DIRECT_GENERALIZED_DIAGONALIZATION TRUE` to solve the generalized eigenproblem
directly. The OT run used only the library preference and the GPU grid setting.

In the OT case the SCF method remains `STRICT` OT with DIIS and the `FULL_KINETIC` preconditioner
in all three configurations. The GPU runs include library calls for auxiliary matrix
diagonalizations during OT. Their total times measure the complete OT energy and force calculation.
