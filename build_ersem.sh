#!/bin/bash
# Install ersem-fabm using ifx
cd ~/Github/fabm
mkdir -p build && cd build

cmake .. \
  -DCMAKE_INSTALL_PREFIX=~/local/oneapi-2025.1.3/fabm-ersem \
  -DFABM_ERSEM_BASE=~/Github/ersem \
  -DFABM_INSTITUTES="ersem" \
  -DCMAKE_Fortran_COMPILER=ifx \
  -DCMAKE_BUILD_TYPE=Release

make -j 4
make install

# Confirm
ls -lh ~/local/oneapi-2025.1.3/fabm-ersem/lib/
ls -lh ~/local/oneapi-2025.1.3/fabm-ersem/include/
