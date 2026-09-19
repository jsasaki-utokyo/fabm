#!/bin/bash
export FC=ifx
export CC=icx
export PREFIX=$HOME/local/oneapi-2025.1.3/fabm
cmake -S . -B build \
  -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_COMPILER=ifx \
  -DCMAKE_INSTALL_PREFIX=$PREFIX

cmake --build build -j 8
cmake --install build
