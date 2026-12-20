# SAI weekly GPU benchmarks

Slurm 3785544 (passed), 8 V100, 8 MPI ranks x 4 threads.

CP2K `370b8f7dc92a818c5a3b9c6eca67b7ad1ccf4288`, inputs `ae624af8c1aa23951a6f2976112ba91c0f9ef09c`.

| Input | Slurm | Elapsed | Apptainer exec (s) | MPI inside SIF (s) | CP2K (s) | Energy (Ha) |
|---|---|---:|---:|---:|---:|---:|
| CsPbI3-500-OT-GPU-grid.inp | COMPLETED | 00:04:46 | 280.62 | 280.13 | 274.57 | -5830.123542988958 |
| Ag500-Gamma-cuSOLVERMp.inp | COMPLETED | 00:02:06 | 122.1 | 121.97 | 116.816 | -18513.807020303702 |
| CsPbI3-500-diag-cuSOLVERMp.inp | COMPLETED | 00:01:41 | 98.55 | 98.4 | 93.003 | -5830.123548103599 |
| Ag192-k222-cuSOLVERMp.inp | COMPLETED | 00:02:08 | 124.56 | 124.42 | 118.739 | -7109.4470006272795 |
