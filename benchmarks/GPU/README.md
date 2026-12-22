# Quickstep GPU benchmarks

These inputs calculate energies and forces with the GPU grid backend. The two 500-atom CsPbI3
benchmarks compare orbital transformation (OT) and diagonalization at the Gamma point. The silver
benchmarks use the Gamma point for 500 atoms and a 2 x 2 x 2 Monkhorst-Pack grid for 192 atoms. The
three diagonalization benchmarks use cuSOLVERMp.

## Running the benchmarks

Use a CUDA build of CP2K with cuSOLVERMp support. On a node with eight NVIDIA V100 GPUs, we
recommend eight MPI ranks with four OpenMP threads per rank. For example, from this directory in a
Slurm allocation with one GPU per rank, run

```sh
export OMP_NUM_THREADS=4
srun -N 1 -n 8 -c 4 --gpus-per-task=1 cp2k.psmp -i QS_diag/Ag500-Gamma-cuSOLVERMp.inp
```

## Reference results

Each benchmark ran once on [Open-SAI](https://www.open-sai.com/?lang=en-US) with the configuration
above and CP2K revision `370b8f7dc9`. Wall time is the maximum total time in the `CP2K` row of the
timing report. Energies are taken from `ENERGY| Total FORCE_EVAL`. Each input has a matching `.ref`
file with the SCF convergence, energy components and timing report.

| Input                                                             | Wall time (s) | Total energy (hartree) |
| ----------------------------------------------------------------- | ------------: | ---------------------: |
| [CsPbI3, OT](QS/CsPbI3-500-OT-GPU-grid.inp)                       |       274.570 |  -5830.123542988958434 |
| [CsPbI3, diagonalization](QS_diag/CsPbI3-500-diag-cuSOLVERMp.inp) |        93.003 |  -5830.123548103599205 |
| [Ag, Gamma point](QS_diag/Ag500-Gamma-cuSOLVERMp.inp)             |       116.816 | -18513.807020303702302 |
| [Ag, k-points](QS_kp/Ag192-k222-cuSOLVERMp.inp)                   |       118.739 |  -7109.447000627279522 |
