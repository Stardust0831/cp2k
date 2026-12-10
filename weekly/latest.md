# SAI weekly GPU benchmarks

Slurm 3532543 (failed), 4 V100, 4 MPI ranks x 4 threads.

CP2K `4bc262f38c50fe8295d95068873ea23b5d6c4f94`, inputs `ae624af8c1aa23951a6f2976112ba91c0f9ef09c`.

| Input | Slurm | Elapsed | CP2K (s) | Energy (Ha) |
|---|---|---:|---:|---:|
| CsPbI3-500-OT-GPU-grid.inp | FAILED | 00:00:08 |  |  |
| Ag500-Gamma-cuSOLVERMp.inp | FAILED | 00:00:04 |  |  |
| CsPbI3-500-diag-cuSOLVERMp.inp | FAILED | 00:00:04 |  |  |
| Ag192-k222-cuSOLVERMp.inp | FAILED | 00:00:05 |  |  |
