# SAI weekly GPU benchmarks

Slurm 3977746 (passed), 8 V100, 8 MPI ranks x 4 threads.

CP2K `a0324121b2837d06c898dd1b7f878384e986908d`, inputs `ae624af8c1aa23951a6f2976112ba91c0f9ef09c`.

| Input | Slurm | Elapsed | Apptainer exec (s) | MPI inside SIF (s) | CP2K (s) | Energy (Ha) |
|---|---|---:|---:|---:|---:|---:|
| CsPbI3-500-OT-GPU-grid.inp | COMPLETED | 00:04:20 | 254.82 | 254.23 | 248.872 | -5830.12354305268 |
| Ag500-Gamma-cuSOLVERMp.inp | COMPLETED | 00:02:29 | 146.47 | 145.99 | 140.299 | -18513.807020224634 |
| CsPbI3-500-diag-cuSOLVERMp.inp | COMPLETED | 00:01:45 | 101.21 | 101.09 | 95.99 | -5830.123548167314 |
| Ag192-k222-cuSOLVERMp.inp | COMPLETED | 00:01:55 | 110.23 | 109.76 | 104.534 | -7109.447000617936 |
