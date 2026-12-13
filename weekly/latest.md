# SAI weekly GPU benchmarks

Slurm 3608418 (passed), 8 V100, 8 MPI ranks x 4 threads.

CP2K `2dac0f2fb739dcff2b5519bf095f7dfa6c293eab`, inputs `ae624af8c1aa23951a6f2976112ba91c0f9ef09c`.

| Input | Slurm | Elapsed | Apptainer exec (s) | MPI inside SIF (s) | CP2K (s) | Energy (Ha) |
|---|---|---:|---:|---:|---:|---:|
| CsPbI3-500-OT-GPU-grid.inp | COMPLETED | 00:04:44 | 279.79 | 279.15 | 274.226 | -5830.123542988958 |
| Ag500-Gamma-cuSOLVERMp.inp | COMPLETED | 00:02:08 | 123.88 | 123.48 | 118.464 | -18513.807020303706 |
| CsPbI3-500-diag-cuSOLVERMp.inp | COMPLETED | 00:01:47 | 103.9 | 103.77 | 98.811 | -5830.123548103599 |
| Ag192-k222-cuSOLVERMp.inp | COMPLETED | 00:02:04 | 121.82 | 121.71 | 116.655 | -7109.447000627277 |
