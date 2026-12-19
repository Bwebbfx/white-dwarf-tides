#!/usr/bin/env bash
# Builds the two C libraries that the Python drivers load (code/libtide.so, code/libcore.so).
# Linux and macOS. On Windows use WSL.
set -euo pipefail
cd "$(dirname "$0")/code"
CC=${CC:-cc}
ARCH=${ARCH:--march=native}   # set ARCH="" if your compiler rejects -march=native (older Apple clang)
$CC -O3 $ARCH -shared -fPIC -o libtide.so tidesolve.c -lm
echo "built code/libtide.so"
# libcore needs a complex matrix multiply (zgemm). Use the OpenBLAS that ships inside numpy if present.
LIB=$(python3 - <<'PY'
import glob, os, numpy
d = os.path.dirname(numpy.__file__)
c = sorted(glob.glob(os.path.join(d, '..', 'numpy.libs', 'libscipy_openblas64_*.so*')) +
           glob.glob(os.path.join(d, '.dylibs', 'libscipy_openblas64_*.dylib')))
print(os.path.realpath(c[0]) if c else '')
PY
)
if [ -n "$LIB" ]; then
  $CC -O3 $ARCH -shared -fPIC -o libcore.so tidecore.c "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -lm
  echo "built code/libcore.so against $LIB"
else
  echo "numpy's bundled OpenBLAS not found; linking the system OpenBLAS (-lopenblas)"
  $CC -O3 $ARCH -shared -fPIC -DSYSTEM_CBLAS -o libcore.so tidecore.c -lopenblas -lm
  echo "built code/libcore.so against system OpenBLAS"
fi
