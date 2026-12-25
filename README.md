# Adelaide

<p>
  <img src="docs/images/icon.svg" width="20%" align="middle" alt="A puppy as a triangle mesh">
  <img src="docs/images/adelaide.svg" width="77%" align="middle" alt="The word Adelaide as a triangle mesh">
</p>

C++17 library with a [Python module](#python) that fills a planar domain with nearly equilateral triangles whose edges are about `h` long. `h` is a number, or a function of the position for [adaptive refinement](#adaptive-refinement). The [method](docs/algorithm.md) is an advancing front on a constrained Delaunay triangulation. The domain is

- a **1D mesh**: points in a plane, joined by segments, or
- one or more **`TopoDS_Face`s** of Open CASCADE in one plane, whose edges are sampled into a 1D mesh.

The triangles use the segments of the 1D mesh as they are. Holes, slits, and lines or points inside the domain are allowed. For [several materials](#materials), every triangle holds a material id, and the mesh conforms to the interfaces between them. The result is always a valid mesh; if the input makes that impossible, an exception says why.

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

`sampleFace(face, h)` gives only the 1D mesh.

### Size that depends on the position

![A mesh that is fine at a corner, one that is fine at the interfaces, and one that is fine where the error is large](docs/images/sizes.svg)

`h` can be a function wherever it can be a number:

```cpp
const auto h = [](adelaide::Point3 p) { return 0.01 + 0.2 * std::hypot(p.x - 1, p.y); };

const auto a = adelaide::triangulate(face, h);
const auto b = adelaide::triangulate(adelaide::splitLongSegments(boundary, h), h);
```

An edge at the place `p` becomes about `h(p)` long, also on the boundary and on interfaces. The function must be positive in the domain. It may be infinite where any length will do.

It may jump, too. Where it grows too fast, edges get shorter than it says, so that they are only about 30 % longer than their neighbours. This keeps the triangles in good shape, and you can change it:

```cpp
adelaide::SizeField h = [](adelaide::Point3 p) { return p.x < 1 ? 0.01 : 0.1; };
h.maxGrowth = 1.1; // 10 %
```

### Adaptive refinement

`mesh.h` has the size at every point of a mesh. Change it where the mesh is too coarse, and `interpolate` makes the function for the next mesh out of it:

```cpp
adelaide::TriMesh mesh = adelaide::triangulate(face, 0.1);
for (int step = 0; step < 10; ++step) {
    const std::vector<double> error = estimateErrors(mesh); // yours, one for each triangle
    std::vector<double> h = mesh.h;
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t)
        if (error[t] > tolerance)
            for (const int v : mesh.triangles[t]) h[v] = 0.5 * mesh.h[v];
    if (h == mesh.h) break; // the error is small enough everywhere
    mesh = adelaide::triangulate(face, adelaide::interpolate(mesh, h));
}
```

[adaptive.cpp](examples/adaptive.cpp) also makes triangles larger where the error is small. `interpolate` takes any values at the points of a mesh, so it can carry your results over to the next mesh as well.

In the same way, a mesh becomes fine at the interfaces between materials only:

```cpp
std::vector<double> h = mesh.h;
for (const adelaide::Segment& s : mesh.segments)
    if (s.w == 0) h[s.a] = h[s.b] = 0.01;
mesh = adelaide::triangulate(faces, adelaide::interpolate(mesh, h));
```

### Materials

![Meshes with several materials](docs/images/materials.svg)

`mesh.matID[t]` is the material of triangle `t`. In a **1D mesh**, segments name the material on their left and on their right. There are two ways to do this:

```cpp
// Interfaces are lines inside the domain.
//                          a  b  edge  w  matLeft  matRight
boundary.segments.push_back({4, 5, 0,    0, STEEL,   COPPER});

// Or every region has a loop of its own, counter-clockwise. The side that two regions
// share is used twice, in opposite directions and with the same `edge`.
boundary.segments.push_back({4, 5, 0, 1, STEEL});
boundary.segments.push_back({5, 4, 0, 1, COPPER});
```

It is enough if one segment of a region names its material.

For **CAD**, give each face its material:

```cpp
const adelaide::TriMesh mesh = adelaide::triangulate({{plate, STEEL}, {inclusion, COPPER}}, h);
```

The faces must not overlap, and must share the edges where they touch. `BRepAlgoAPI_BuilderAlgo` makes such faces out of any others; [solder.cpp](examples/solder.cpp) shows how. Faces that touch without a common edge are an error, never a mesh with a crack.

### Result

| `TriMesh` | |
| --- | --- |
| `points` | The points of the 1D mesh, unchanged and in the same order, then the new ones |
| `triangles` | Three point indices each, counter-clockwise about the normal |
| `matID` | The material of each triangle, 0 if you give none |
| `segments` | The 1D mesh with the new point indices, and the materials on both sides. `w` is 0 on interfaces. `edge` is your number, or for faces the index of the edge in `TopExp::MapShapes` |
| `source` | For each point its index in the 1D mesh, or -1 for a new one |
| `h` | For each point the edge length that was wanted there |

### Options

| `Options` | Default | |
| --- | --- | --- |
| `interior` | `Left` | `EvenOdd` ignores the direction of the segments |
| `normal` | from the input | Side of the plane that the triangles face. With `Left` it follows from the loops, and a value only checks them |
| `smoothingSweeps` | 3 | 0 turns smoothing off |
| `planeTolerance` | 1e-3 | Allowed distance from the plane, in units of `h`, or of the domain if that is smaller |
| `maxHalvings` | 20 | How often a piece of a CAD edge may be [halved](docs/algorithm.md#32-chords-that-cross) where `h` is too coarse for it, for example along thin layers |

The first two are for 1D meshes only; a CAD face has a direction.

### Errors

Every error is an `adelaide::Error` with a message in `what()`, a `code()`, and in `edges()` the edges that it is about. What your own `h` throws is passed on, and too little memory is a `std::bad_alloc`.

| `ErrorCode` | |
| --- | --- |
| `InvalidInput` | `h` is not positive or far too small, an index or a coordinate is out of range |
| `OpenBoundary` | The segments do not form closed loops |
| `NotPlanar` | The points or the faces are not in one plane, or a face is curved |
| `Crossing` | Segments cross or overlap, or faces touch without a common edge |
| `WrongLoops` | The loops do not enclose a domain, for example if a hole runs the wrong way, or faces overlap |
| `WrongMaterials` | No segments separate two materials, or one is given for the outside |
| `SamplingFailed` | Open CASCADE cannot evaluate an edge or the surface |

The functions have no global state, so faces can be meshed in several threads at once. 128 KB of stack are enough, however large the mesh is.

### Robustness

Whatever the input is, you should get a valid mesh or an error that says why, never a broken mesh, a crash or a program that does not end. All decisions about the triangles are exact, and the time hardly depends on the shape. There is a test for every problem that was found on the way, and more tests with random input. These can run for as long as you like:

```sh
ADELAIDE_TEST_SECONDS=600 build/tests/adelaide_tests --gtest_filter='Random*'
```

Some limits remain:

- Points that are closer than 1e-12 of the largest coordinate count as one, and so do vertices of CAD faces that are closer than 1e-7. What is thinner than that is lost.
- `h` cannot be smaller than that either: 1e-12 of the largest coordinate. Coordinates and `h` may be as large as 1e30, `h` and the domain as small as 1e-30.
- More than a billion triangles are an error.
- `h` is only looked at in places up to `h` apart. A spot that is smaller can be missed, unless `h` grows with the distance from it.

## Python

```sh
cmake -B build -DADELAIDE_BUILD_PYTHON=ON
cmake --build build -j
```

This builds the module `adelaide` for the `python3` of your shell, or for another one with `-DPython3_EXECUTABLE=/path/to/python3`. Nothing else is needed, not even NumPy.

The build and `cmake --install` also append the folder of the module to `PYTHONPATH`. They cannot do this in a shell that is already open, so they add it to the file that your shell reads when it starts, such as `~/.bashrc`. Open a new shell, or `source` that file. The folder replaces the one of the last build or installation. This works for bash, zsh, fish and sh; otherwise the build only prints the folder. `-DADELAIDE_SET_PYTHONPATH=OFF` turns it off.

```python
import adelaide
import numpy as np

h = lambda x, y: 0.01 + 0.2 * x

boundary = adelaide.Mesh1D(points=[(0, 0), (2, 0), (2, 1), (0, 1)],
                           segments=[(0, 1), (1, 2), (2, 3), (3, 0)])
mesh = adelaide.triangulate(adelaide.splitLongSegments(boundary, h), h)

points = np.array(mesh.points)
triangles = np.array(mesh.triangles)
```

Names and meanings are those of C++, so all of the above applies. What is different:

- `h` is a number, what `interpolate` returns, or a function. The function takes `x` and `y`, or `x`, `y` and `z`, or a point `p` with `p.x`, `p.y` and `p.z`.
- The members of a mesh are read-only. `np.array` copies them, and `np.asarray` does not. Without NumPy they work like lists: `mesh.triangles[0]` is a tuple. What you give can be a list or an array.
- Options are named arguments: `triangulate(boundary, h, interior="EvenOdd", maxGrowth=1.1)`.
- `adelaide.Error` has a `code`, such as `"Crossing"`, and `edges`.
- CAD faces come from a BREP file of Open CASCADE. For one face or several, `sampleFaces` gives only the 1D mesh.

```python
plate, inclusion = adelaide.readFaces("part.brep")
mesh = adelaide.triangulate([(plate, STEEL), (inclusion, COPPER)], 0.1)

# Adaptive refinement: half the size where the error of a triangle is too large
sizes = np.array(mesh.h)
sizes[np.array(mesh.triangles)[error > tolerance]] *= 0.5
mesh = adelaide.triangulate([(plate, STEEL), (inclusion, COPPER)], adelaide.interpolate(mesh, sizes))
```

`help(adelaide)` describes everything.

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
| Python | 3.9 or later with its headers, only for the [Python module](#python) |

On Ubuntu 24.04, `apt install libocct-data-exchange-dev libtbb-dev` installs all that the CMake files of Open CASCADE ask for, and `apt install python3-dev` the headers of Python.

## Build and test

```sh
cmake -B build
cmake --build build -j
cd build && ctest
```

GoogleTest is downloaded if it is not installed. The tests of the Python module are part of `ctest` if you build it; you can also run them with `python3 python/test_adelaide.py`.

The [examples](examples) are in `build/examples`. All take `h` as their first argument, except `adaptive`: that takes the error that is allowed.

| Example | Input | Output |
| --- | --- | --- |
| `mesh1d` | A square with a hole as a 1D mesh | OBJ file |
| `faces` | The planar faces of a block with a hole, or of a CAD file: `faces 0.5 part.brep` | OBJ file |
| `interfaces` | Layers and coated fibres: interfaces as lines in a 1D mesh | VTK file with `matID` |
| `grains` | A polycrystal: a loop around every grain | VTK file with `matID` |
| `solder` | Overlapping CAD faces, which it cuts and fuses first | VTK file with `matID` |
| `adaptive` | A square of two materials and a function that rises steeply in it | VTK file for each step |

The last four also check, from the triangles alone, that the mesh conforms to every interface and to the boundary.

## Performance

One million triangles take about 3 seconds on one core, and about three times as long if `h` is a function that varies steeply everywhere. A Python function as `h` takes about a quarter longer than the same one in C++. With a constant `h`, edges are 0.999 ± 0.015 `h` long and 99.4 % of the inner points have six neighbours.
