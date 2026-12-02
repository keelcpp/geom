# stem::geom

2D/ND computational geometry, scattered-data interpolation, and linear assignment primitives built on [`keel`](https://github.com/keelcpp/keel).

## Features

- **Polygons**: `polyarea` (shoelace area), `inpolygon_point`, `inpolygon` (ray-casting with exact edge/vertex boundary inclusion).
- **Convex Hull & Alpha-Shape Boundary**: `convhull` (Andrew's monotone chain), `boundary` (shrink-factor Delaunay boundary extraction).
- **2D Delaunay Triangulation**: `delaunay` (scale-invariant Bowyer–Watson incremental triangulation with co-circular and duplicate-point handling).
- **Scattered Interpolation**: `griddata` (Delaunay barycentric `Linear`, `Nearest`, Sibson `Natural` neighbor via Watson circumcenter areas, Clough–Tocher C1 `Cubic`, and Sandwell `BiharmonicV4` spline) and `griddatan_nearest` (ND nearest-neighbor).
- **2D Histogram Binning**: `histcounts2`.
- **Linear Assignment / Bipartite Matching**: `matchpairs` (Jonker–Volgenant Hungarian algorithm with dynamic cost scaling, `Inf`/`NaN` guards, and min/max modes).
- Zero STL in public headers, compiles cleanly under `-fno-exceptions -fno-rtti`.
- Differential reference test suite (`tests/verify_reference.py`) validated against NumPy, SciPy, and MATLAB.

## Usage

```cpp
#include <stem/geom.h>

const keel::f64 x[4] = {0.0, 2.0, 2.0, 0.0};
const keel::f64 y[4] = {0.0, 0.0, 3.0, 3.0};
auto area = stem::geom::polyarea(x, y); // 6.0
```

## Build & Test

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

`-fno-exceptions -fno-rtti` build:

```bash
cmake -S . -B build-noeh -DCMAKE_BUILD_TYPE=Release -DSTEM_GEOM_NO_EXCEPTIONS_RTTI=ON
cmake --build build-noeh -j
ctest --test-dir build-noeh --output-on-failure
```
