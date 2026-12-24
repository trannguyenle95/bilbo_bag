#!/usr/bin/env bash
# Build the OSQP sources of the repository as a MEX function for GNU Octave.
set -euo pipefail
sources="$1/novel-DMP-constraints-main/simulations/utils/gmp_lib/deps/OSQP"
target="$2"
work="$(mktemp -d)"
cp -r "$sources/." "$work/"
cd "$work"
touch matrix.h  # part of mex.h in GNU Octave
mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCTRLC=OFF \
      -DUNITTESTS=OFF -DENABLE_MKL_PARDISO=OFF ../osqp_sources
cmake --build . --target osqpstatic -- -j2
cd ..
q=osqp_sources/lin_sys/direct/qdldl
mkoctfile --mex -O2 -Iosqp_sources/include -I"$q" -I"$q/qdldl_sources/include" -I"$q/amd/include" \
          osqp_mex.cpp build/out/libosqp.a -o osqp_mex.mex
mkdir -p "$target"
cp osqp.m osqp_mex.mex "$target/"
cd /
rm -rf "$work"
