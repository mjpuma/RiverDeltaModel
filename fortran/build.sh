#!/bin/sh
# Build the delta model with gfortran.
#   sh fortran/build.sh          then run ../fortran/delta from an empty directory
set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
# Locate macOS system libraries using the selected SDK.
if [ "$(uname -s)" = Darwin ] && command -v xcrun >/dev/null 2>&1; then
    if [ -z "${SDKROOT:-}" ]; then
        SDKROOT=$(xcrun --sdk macosx --show-sdk-path)
    fi
    export SDKROOT
    export LIBRARY_PATH="$SDKROOT/usr/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"
fi
gfortran -O2 -ffp-contract=off -w -ffree-line-length-none -o delta \
  delta5_main.f95 backwater.f95 bed_elev.f95 incise.f95 incise_H.f95 \
  sedplain.f95 slope5.f95 strat3D.f95 tim_visit.f95
echo "built $here/delta"
