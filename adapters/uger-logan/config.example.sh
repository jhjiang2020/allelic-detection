# Site settings for the UGER Logan adapter. Copy to config.sh next to your scan
# directory, edit, and pass it with --config. Every path must be on shared
# storage that compute nodes can read; /tmp and workstation paths are not.

# Python with allelic-detection installed (pip install <repo>) on the cluster.
ALLELIC_PYTHON=/path/to/conda/envs/allelic/bin/python

# RedHat8 workers ship no system C++ compiler. Point at a conda-forge g++
# (x86_64-conda-linux-gnu-c++); the scanner links its C++ runtime statically.
CXX=/path/to/conda/envs/<env>/bin/x86_64-conda-linux-gnu-c++

# zstd >= 1.4 on the compute nodes.
ZSTD=/path/to/conda/bin/zstd

QUEUE=broad
OS_FAMILY=RedHat8
H_RT=6:00:00          # generous walltime is free; only elapsed time is billed
H_VMEM=8G             # single slot; zstd is capped at 2 GB of window memory
MAX_CONCURRENT=10     # -tc; bounds shared network bandwidth
