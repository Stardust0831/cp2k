# SAI weekly GPU benchmarks

Slurm 3533575 (passed), 8 V100, 8 MPI ranks x 4 threads.

CP2K `4bc262f38c50fe8295d95068873ea23b5d6c4f94`, inputs `ae624af8c1aa23951a6f2976112ba91c0f9ef09c`.

| Input | Slurm | Elapsed | Apptainer exec (s) | MPI inside SIF (s) | CP2K (s) | Energy (Ha) |
|---|---|---:|---:|---:|---:|---:|
| CsPbI3-500-OT-GPU-grid.inp | COMPLETED | 00:06:19 | 375.1 | 367.17 | 306.365 | -5830.123542988959 |
| Ag500-Gamma-cuSOLVERMp.inp | COMPLETED | 00:04:02 | 238.73 | 233.61 | 155.508 | -18513.807020303706 |
| CsPbI3-500-diag-cuSOLVERMp.inp | COMPLETED | 00:01:55 | 110.87 | 110.75 | 104.62 | -5830.123548103599 |
| Ag192-k222-cuSOLVERMp.inp | COMPLETED | 00:02:23 | 139.16 | 139.04 | 132.522 | -7109.447000627278 |
