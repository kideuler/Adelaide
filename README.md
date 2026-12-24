# Adelaide

![The word Adelaide as a triangle mesh](docs/images/adelaide.svg)

C++17 library that fills a planar domain with nearly equilateral triangles whose edges are about `h` long. The [method](docs/algorithm.md) is an advancing front on a constrained Delaunay triangulation. The domain is

- a **1D mesh**: points in a plane, joined by segments, or
- a planar **`TopoDS_Face`** of Open CASCADE, whose edges are sampled into a 1D mesh.

The triangles use the segments of the 1D mesh as they are. Holes, slits, and lines or points inside the domain are allowed. The result is always a valid mesh; if the input makes that impossible, an exception says why.

## Use

### 1D mesh

```cpp
#include <adelaide/adelaide.hpp>

const double h = 0.1;

adelaide::Mesh1D boundary;
boundary.points = {{0, 0}, {2, 0}, {2, 1}, {0, 1}};    // or {x, y, z} in any plane
boundary.segments = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};  // the domain is on the left of each
boundary = adelaide::splitLongSegments(boundary, h);   // not needed if they are at most h long

const adelaide::TriMesh mesh = adelaide::triangulate(boundary, h);
for (const auto& [a, b, c] : mesh.triangles) {
    // corners: mesh.points[a], mesh.points[b], mesh.points[c]
}
```

Outer loops run counter-clockwise, holes clockwise. If your segments have no such direction, set `Options::interior` to `Interior::EvenOdd`.

### `TopoDS_Face`

```cpp
#include <adelaide/occt.hpp>

const adelaide::TriMesh mesh = adelaide::triangulate(face, h);
```

![Meshes of four CAD faces](docs/images/faces.svg)

`sampleFace(face, h)` gives only the 1D mesh. Faces that share an edge get the same points on it, unless one of them needs [more points](docs/algorithm.md#32-chords-that-cross) there.

### Result

| `TriMesh` | |
| --- | --- |
| `points` | The points of the 1D mesh, unchanged and in the same order, then the new ones |
| `triangles` | Three point indices each, counter-clockwise about the normal |
| `segments` | The 1D mesh with the new point indices. `edge` is your number, or for a face the index of the edge in `TopExp::MapShapes` |
| `source` | For each point its index in the 1D mesh, or -1 for a new one |

### Options

| `Options` | Default | |
| --- | --- | --- |
| `interior` | `Left` | `EvenOdd` ignores the direction of the segments |
| `normal` | from the input | Side of the plane that the triangles face. With `Left` it follows from the loops, and a value only checks them |
| `smoothingSweeps` | 3 | 0 turns smoothing off |
| `planeTolerance` | 1e-3 | Allowed distance from the plane, in units of `h` |
| `maxHalvings` | 5 | How often the pieces of a CAD edge may be halved to keep chords from crossing |

The first two are for 1D meshes only; a CAD face has a direction.

### Errors

Every error is an `adelaide::Error` with a message in `what()`, a `code()`, and in `edges()` the edges that it is about.

| `ErrorCode` | |
| --- | --- |
| `InvalidInput` | `h` is not positive or far too small, an index or a coordinate is out of range |
| `OpenBoundary` | The segments do not form closed loops |
| `NotPlanar` | A point is not in the plane, or the surface of the face is curved |
| `Crossing` | Segments cross or overlap |
| `WrongLoops` | The loops do not enclose a domain, for example if a hole runs the wrong way |
| `SamplingFailed` | Open CASCADE cannot evaluate an edge or the surface |

The functions have no global state, so faces can be meshed in several threads at once.

## Add it to your project

```cmake
include(FetchContent)
FetchContent_Declare(Adelaide
    GIT_REPOSITORY https://github.com/kideuler/Adelaide.git
    GIT_TAG main)
FetchContent_MakeAvailable(Adelaide)

target_link_libraries(your_target PRIVATE Adelaide::adelaide)
```

`add_subdirectory` works the same way. After `cmake --install`, so does `find_package(Adelaide REQUIRED)`.

| Needed | |
| --- | --- |
| CMake | 3.16 or later |
| Open CASCADE | 7.6 or later, tested with 7.6.3 and 8.0.2. Not needed with `-DADELAIDE_WITH_OCCT=OFF`; then only 1D meshes can be the input |

On Ubuntu 24.04, `apt install libocct-data-exchange-dev libtbb-dev` installs all that the CMake files of Open CASCADE ask for.

## Build and test

```sh
cmake -B build
cmake --build build -j
cd build && ctest
```

GoogleTest is downloaded if it is not installed. Two [examples](examples) write OBJ files: `build/examples/mesh1d` and `build/examples/faces [h] [file.brep]`.

## Performance

One million triangles take 2.5 to 3 seconds on one core. In that mesh, edges are 0.999 ± 0.015 `h` long and 99.4 % of the inner points have six neighbours.
