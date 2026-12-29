# Source from a build script. The default makes no assumption about CPU vector width.
export CXX="${CXX:-g++}"
if [ -z "${CXXFLAGS:-}" ]; then
   CXXFLAGS="-O3 -std=c++17 -shared -fPIC"
   case "${FAST_ARCH:-0}" in
     0) ;;
     1) CXXFLAGS="$CXXFLAGS -march=native" ;;
     recorded) CXXFLAGS="-Ofast -march=native -fopenmp-simd -mprefer-vector-width=512 -std=c++17 -shared -fPIC" ;;
     *) echo 'FAST_ARCH may be 0, 1, or recorded.' >&2; exit 2 ;;
   esac
fi
export CXXFLAGS

