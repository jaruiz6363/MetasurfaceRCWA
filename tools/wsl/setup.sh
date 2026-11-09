#!/bin/bash
# Sets up the reference solvers in WSL (Ubuntu 22.04): MEEP (FDTD) from conda-forge and S4 (RCWA),
# built from source, both in the conda environment "emsim" under ~/miniforge3.
#   wsl -d Ubuntu-22.04 -- bash /mnt/c/GIT/MetasurfaceRCWA/tools/wsl/setup.sh
set -euo pipefail

MF=~/miniforge3
ENV=emsim
S4_REPO=https://github.com/phoebe-p/S4.git   # Python 3 fork of Stanford's S4
S4_COMMIT=9569f5e

if [ ! -x "$MF/bin/conda" ]; then
    curl -fsSL -o /tmp/mf.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash /tmp/mf.sh -b -p "$MF"
fi
if [ ! -d "$MF/envs/$ENV" ]; then
    "$MF/bin/mamba" create -y -q -n "$ENV" -c conda-forge python=3.11 "pymeep=*=mpi_mpich_*" \
        numpy scipy matplotlib h5py openblas fftw libboost-devel cxx-compiler make git
fi
source "$MF/bin/activate" "$ENV"
P=$CONDA_PREFIX

if ! (cd /tmp && python -c "import S4" 2>/dev/null); then
    [ -d ~/S4 ] || git clone -q "$S4_REPO" ~/S4
    cd ~/S4
    git checkout -q "$S4_COMMIT"
    make clean >/dev/null
    make -j"$(nproc)" S4_pyext \
        CXX=x86_64-linux-gnu-g++ CC=x86_64-linux-gnu-gcc \
        BLAS_LIB="-L$P/lib -lopenblas" LAPACK_LIB="-L$P/lib -lopenblas" \
        FFTW3_INC="-I$P/include" FFTW3_LIB="-L$P/lib -lfftw3" \
        CHOLMOD_LIB= CHOLMOD_INC= \
        BOOST_PREFIX="$P" BOOST_INC="-I$P/include" BOOST_LIBS="-L$P/lib -lboost_serialization" \
        > /tmp/s4-build.log 2>&1 || { tail -30 /tmp/s4-build.log; exit 1; }
fi

cd /tmp
python -c "import meep; print('MEEP', meep.__version__)" 2>&1 | grep MEEP
python -c "import S4; S = S4.New(Lattice=1.0, NumBasis=1); print('S4 loads from', S4.__file__)"
