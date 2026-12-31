# SAI cuSOLVERMp tester

Computing resources are provided by [OPEN-SAI](https://www.open-sai.com/?lang=en-US) (Open Source Supercomputing Center of SAI).

Four V100 GPUs, four MPI ranks and four OpenMP threads per rank. Tests run inside the complete build-verified CP2K Apptainer image.

[Latest report](report.txt) · [Detailed results](summary.md) · [Test](https://github.com/Stardust0831/cp2k/actions/runs/53041687181) · [Publication](https://github.com/Stardust0831/cp2k/actions/runs/53041687181)

Raw inputs, outputs and provenance are retained on SAI and, when uploaded, in Action artifacts for 90 days. The source commit in the report identifies the tested image.

An isolated self-hosted runner on the relay VPS checks hourly for new development/16V100 builds and refreshes the test each Beijing day. SAI accepts only the fixed tester commands through a dedicated restricted SSH key.
