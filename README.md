# Adelaide

![A puppy and the word Adelaide as one triangle mesh](docs/images/adelaide.svg)

[![Tests](https://github.com/kideuler/Adelaide/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/kideuler/Adelaide/actions/workflows/tests.yml)

C++17 library with a [Python module](#python) that fills planar domains and curved surfaces with nearly equilateral triangles, and solids with tetrahedra. All edges are about `h` long. `h` is a number, or a function of the position for [adaptive refinement](#adaptive-refinement). The [method](docs/algorithm.md) is an advancing front on a constrained Delaunay triangulation. The domain is

- a [1D mesh](#1d-mesh): points in a plane, joined by segments,
- one or more [`TopoDS_Face`s](#topods_face) of Open CASCADE, plane or curved, up to a whole CAD model,
- [any other surface](#any-surface): a function that turns two parameters into a point in space, or
- a [solid](#solid), given as a surface mesh: the triangles around it.

The segments of a 1D mesh and the triangles of a surface mesh are used as they are. Holes, slits, and lines or points inside the domain are allowed. For [several materials](#materials), every triangle or tetrahedron holds a material id, and the mesh conforms to the interfaces between them. The result is always a valid mesh; if the input makes that impossible, an exception says why.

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

const adelaide::TriMesh one = adelaide::triangulate(face, h);
const adelaide::TriMesh all = adelaide::triangulate(shape, h); // every face of a solid, for example
```

![Meshes of three CAD models](docs/images/solids.svg)

All points of the mesh are on the surface. Where that bends too much for `h`, the edges are shorter. Faces that share an edge share the points on it, so the mesh of a solid is closed. In the mesh of a shape, `matID` is the number of the face; [you can choose it](#materials), too.

If a face has a crease inside, like some imported splines, the triangles cut it off. Let `ShapeUpgrade_ShapeDivideContinuity` of Open CASCADE divide the face there first.

For a face in a plane, `sampleFace(face, h)` gives only the 1D mesh.

![Meshes of four CAD faces](docs/images/faces.svg)

### Any surface

```cpp
const double pi = std::acos(-1.0);
const auto torus = [](double u, double v) {
    const double r = 3 + std::cos(v);
    return adelaide::Point3{r * std::cos(u), r * std::sin(u), std::sin(v)};
};

const adelaide::Patch patch{torus, adelaide::rectangle(0, 2 * pi, 0, 2 * pi)};
const adelaide::TriMesh mesh = adelaide::triangulate(patch, h);
```

![Meshes of a tank, a knotted tube and a shell](docs/images/surfaces.svg)

The function can be a formula, a spline, or a call to your own CAD kernel. Edges are about `h` long in space, however the function stretches them. It is only evaluated: nothing is ever projected onto the surface.

- **The boundary** is a 1D mesh with points `{u, v}`. It can have holes, lines inside and materials, like any other one. Segments that are too long are cut into pieces.
- **Sides that meet in space are joined**, so the torus is a closed mesh. This works for several patches as well: `adelaide::triangulate({wall, top, bottom}, h)`. A side can also be a single point, like the poles of a sphere.
- **The surface has to be smooth.** Where it has a crease, let the sides of two patches meet, or put a line inside the boundary (`side = 0`).
- **Derivatives** are not needed. But if the function returns them too, as a `SurfacePoint{p, du, dv}`, it is called only about 4 times per triangle instead of 10.

[tank.cpp](examples/tank.cpp) makes the first picture out of three functions.

### Solid

```cpp
adelaide::Mesh2D surface;
surface.points = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
surface.facets = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}}; // counter-clockwise from outside
surface = adelaide::splitLongEdges(surface, h);                // not needed if they are fine enough

const adelaide::TetMesh solid = adelaide::tetrahedralize(surface, h);
for (const auto& [a, b, c, d] : solid.tets) {
    // corners: solid.points[a], solid.points[b], solid.points[c], solid.points[d]
}
```

![A bracket as a surface mesh, and its tetrahedra](docs/images/tetrahedra.svg)

The surface can also be a mesh from `triangulate`, of a CAD solid or of several patches:

```cpp
const adelaide::TetMesh solid = adelaide::tetrahedralize(adelaide::triangulate(shape, h), h);
```

- **The surface is kept.** No point of it moves, and no point is added to it. So its triangles should have good shapes and edges of about `h`. `splitLongEdges` makes a coarse surface finer. The new points are on the old triangles.
- **Beside the surface**, edges are as long as those on it. From there on they get longer or shorter, until they are as long as `h`.
- **Cavities** are closed surfaces, too. All triangles face away from the solid. If yours have no such direction, set `Options::interior` to `Interior::EvenOdd`.
- **Walls inside** divide a solid into [materials](#materials), or the tetrahedra just follow them (`side = 0`). They may end anywhere. Points without triangles are allowed, too.

![A block with coated balls, and one that is fine around a small ball](docs/images/composite.svg)

[composite.cpp](examples/composite.cpp) makes a block like the first one.

### Size that depends on the position

![A mesh that is fine at a corner, one that is fine at the interfaces, and one that is fine where the error is large](docs/images/sizes.svg)

`h` can be a function wherever it can be a number:

```cpp
const auto h = [](adelaide::Point3 p) { return 0.01 + 0.2 * std::hypot(p.x - 1, p.y); };

const auto a = adelaide::triangulate(face, h);
const auto b = adelaide::triangulate(adelaide::splitLongSegments(boundary, h), h);
const auto c = adelaide::tetrahedralize(adelaide::splitLongEdges(surface, h), h);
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

For a solid, use `mesh.tets` instead of `mesh.triangles`. The next mesh is `tetrahedralize(splitLongEdges(surface, h), h)` with the new `h` and the same coarse `surface` as before.

In the same way, a mesh becomes fine at the interfaces between materials only:

```cpp
std::vector<double> h = mesh.h;
for (const adelaide::Segment& s : mesh.segments)
    if (s.side == 0) h[s.a] = h[s.b] = 0.01;
mesh = adelaide::triangulate(faces, adelaide::interpolate(mesh, h));
```

### Materials

![Meshes with several materials](docs/images/materials.svg)

`mesh.matID[t]` is the material of triangle `t`. In a **1D mesh**, segments name the material on their left and on their right. There are two ways to do this:

```cpp
// Interfaces are lines inside the domain.
//                          a  b  edge  side  matLeft  matRight
boundary.segments.push_back({4, 5, 0,    0,    STEEL,   COPPER});

// Or every region has a loop of its own, counter-clockwise. The side that two regions
// share is used twice, in opposite directions and with the same `edge`.
boundary.segments.push_back({4, 5, 0, 1, STEEL});
boundary.segments.push_back({5, 4, 0, 1, COPPER});
```

It is enough if one segment of a region names its material.

In the surface of a **solid**, triangles do the same:

```cpp
//                        a  b  c  face  side  matBehind  matFront
surface.facets.push_back({4, 5, 6, 0,    0,    STEEL,     COPPER});

// Or every part has its whole surface, and both use the triangles between them.
surface.facets.push_back({4, 5, 6, 0, 1, STEEL});
surface.facets.push_back({6, 5, 4, 0, 1, COPPER});
```

The normal of a triangle points to its front, from where `a`, `b` and `c` are counter-clockwise. In a surface from `triangulate(shape, h)`, `face` is the number of the CAD face. So the triangles of a face between two solids are easy to find, and get `side = 0` and both materials.

For **CAD**, give each face its material:

```cpp
const adelaide::TriMesh mesh = adelaide::triangulate({{plate, STEEL}, {inclusion, COPPER}}, h);
```

The faces must not overlap, and must share the edges where they touch. `BRepAlgoAPI_BuilderAlgo` makes such faces out of any others; [solder.cpp](examples/solder.cpp) shows how. `BRepBuilderAPI_Sewing` is enough if they only lie side by side, as in IGES files. Faces that touch without a common edge are an error, never a mesh with a crack.

For **other surfaces**, `Patch{surface, boundary, STEEL}` is the material where the segments name none.

### Result

| `TriMesh` | |
| --- | --- |
| `points` | The points on the boundary and on lines inside, then the new ones. Those of a 1D mesh are unchanged and in the same order |
| `triangles` | Three point indices each, counter-clockwise about the normal |
| `matID` | The material of each triangle, 0 if you give none |
| `segments` | The 1D mesh with the new point indices, and the materials on both sides. `side` is 0 on interfaces and where sides are joined. `edge` is your number, or for faces the index of the edge in `TopExp::MapShapes` |
| `source` | For each point its index in the 1D mesh, or -1 for a new one. For several patches the points of all boundaries are counted, one patch after the other |
| `h` | For each point the edge length that was wanted there |

| `TetMesh` | |
| --- | --- |
| `points` | The points of the surface, unchanged and in the same order, then the new ones |
| `tets` | Four point indices each. The first three are counter-clockwise, seen from the last one |
| `matID` | The material of each tetrahedron, 0 if you give none |
| `facets` | The triangles of the surface with the new point indices, and the materials on both sides. `face` is your number |
| `source`, `h` | As above |

### Options

| `Options` | Default | |
| --- | --- | --- |
| `interior` | `Oriented` | `EvenOdd` ignores the direction of the segments, or of the triangles around a solid |
| `normal` | from the input | Side of the plane that the triangles face. With `Oriented` it follows from the loops, and a value only checks them |
| `smoothingSweeps` | 3 | 0 turns smoothing off |
| `planeTolerance` | 1e-3 | Allowed distance from the plane, in units of `h`, or of the domain if that is smaller. CAD faces that are farther from one plane count as curved |
| `maxHalvings` | 20 | How often a piece of a CAD edge may be [halved](docs/algorithm.md#32-chords-that-cross) where `h` is too coarse for it, for example along thin layers |
| `maxTurn` | 45 | By how many degrees a curved surface may turn along one edge. Where `h` is too long for that, the edges are shorter |
| `keepSegments` | `false` | Keeps the segments of a `Patch` as they are, instead of cutting them |
| `improvementRounds` | 4 | How often all tetrahedra get better shapes. With 0 some of them are flat |
| `shouldStop` | none | A function that can [stop a run](#stop-a-run) |

CAD faces ignore the first two, since they have a direction, and a `Patch` ignores `normal`: its triangles face the side that `du × dv` points to if its boundary runs counter-clockwise. Solids only use `interior`, `improvementRounds` and `shouldStop`.

### Stop a run

```cpp
std::atomic<bool> isCancelled{false}; // another thread sets it, for example that of a window

adelaide::Options options;
options.shouldStop = [&] { return isCancelled.load(); };
adelaide::TetMesh mesh = adelaide::tetrahedralize(surface, h, options);
```

`shouldStop` is called at the start and then about ten times a second. When it returns `true`, the function throws the error `Stopped`. It is called in the thread that makes the mesh, so it can also look at a clock, or handle the events of a window. All functions that make a mesh have this option.

### Errors

Every error is an `adelaide::Error` with a message in `what()` and a `code()`. `segments()` or, for solids, `facets()` are the indices of those that it is about. `edges()` are the numbers `edge` of these segments, or for CAD faces the indices of the edges. What your own functions throw is passed on, and too little memory is a `std::bad_alloc`.

| `ErrorCode` | |
| --- | --- |
| `InvalidInput` | `h` is not positive or far too small, an index or a coordinate is out of range |
| `OpenBoundary` | The segments do not form closed loops, or the triangles no closed surface |
| `NotPlanar` | The points of a 1D mesh are not in one plane |
| `Crossing` | Segments or the triangles around a solid cross or overlap, or faces touch without a common edge |
| `WrongLoops` | They do not enclose a domain, for example if a hole runs the wrong way, or if faces or solids overlap |
| `WrongMaterials` | Nothing separates two materials, or one is given for the outside |
| `SamplingFailed` | A surface jumps, folds back on itself or has far too many bends, or a CAD edge is broken |
| `TooCoarse` | The triangles are too large for a sharp bend of the surface, and smaller ones do not help or are not allowed |
| `NoRoom` | Walls of a solid are so close to each other that no numbers are left between them |
| `Stopped` | [`shouldStop`](#stop-a-run) has returned `true` |

The functions have no global state, so faces and solids can be meshed in several threads at once. 128 KB of stack are enough, however large the mesh is.

### Robustness

Whatever the input is, you should get a valid mesh or an error that says why, never a broken mesh, a crash or a program that does not end. All decisions about the triangles and tetrahedra are exact, and the time hardly depends on the shape. There is a test for every problem that was found on the way, and more tests with random input. These can run for as long as you like:

```sh
ADELAIDE_TEST_SECONDS=600 build/tests/adelaide_tests --gtest_filter='Random*'
```

In a [comparison](#comparison-with-tetgen-and-gmsh) with 4,679 solids, Adelaide has meshed 4,676 of them right. TetGen and Gmsh, with the best settings that were found for them, have meshed 4,477 and 4,481.

Some limits remain:

- Points that are closer than 1e-12 of the largest coordinate count as one, and so do vertices of CAD faces that are closer than 1e-7. What is thinner than that is lost.
- `h` cannot be smaller than that either: 1e-12 of the largest coordinate. Coordinates and `h` may be as large as 1e30, `h` and the domain as small as 1e-30.
- More than a billion triangles or 250 million tetrahedra are an error.
- `h` is only looked at in places up to `h` apart. A spot that is smaller can be missed, unless `h` grows with the distance from it.
- Tetrahedra are only as good as the surface lets them be. Beside narrow triangles, at sharp edges and in thin places some of them stay flat. And beside triangles that are larger than `h`, they are larger, too.
- A solid can take many minutes if its surface has thousands of long and very narrow triangles that run past each other in different directions. That was so with one of the 4,679 solids of the [comparison](#comparison-with-tetgen-and-gmsh).
- Bends of a surface with a radius of less than `h`/10 are taken for sharp edges: the triangles cut them off. Two walls that are closer to each other than `h`/10 can cross in the mesh, since only its points are on the surface.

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
- `adelaide.Error` has a `code`, such as `"Crossing"`, `segments`, `facets` and `edges`.
- Ctrl+C [stops a run](#stop-a-run). Other threads go on in the meantime. They can stop it, too, if you give the function `shouldStop=event.is_set`, where `event` is a `threading.Event`.
- The function of a `Patch` returns `(x, y, z)`, or `((x, y, z), (xu, yu, zu), (xv, yv, zv))` with the derivatives.
- CAD faces come from a BREP file of Open CASCADE. For faces in one plane, `sampleFaces` gives only the 1D mesh.

```python
# A curved surface
pipe = adelaide.Patch(lambda u, v: (np.cos(u), np.sin(u), v), adelaide.rectangle(0, 2 * np.pi, 0, 5))
mesh = adelaide.triangulate(pipe, 0.1)

# CAD faces
plate, inclusion = adelaide.readFaces("part.brep")
mesh = adelaide.triangulate([(plate, STEEL), (inclusion, COPPER)], 0.1)

# A solid. The surface can also be the mesh of CAD faces
surface = adelaide.Mesh2D([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
                          [(0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)])
solid = adelaide.tetrahedralize(adelaide.splitLongEdges(surface, 0.1), 0.1)
tets = np.array(solid.tets)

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
| Open CASCADE | 7.6 or later, tested with 7.6.3, 7.9 and 8.0.2. Not needed with `-DADELAIDE_WITH_OCCT=OFF`; then CAD faces cannot be the input |
| Python | 3.9 or later with its headers, only for the [Python module](#python) |

On Ubuntu 24.04 or later, `apt install libocct-data-exchange-dev libtbb-dev` installs all that the CMake files of Open CASCADE ask for, and `apt install python3-dev` the headers of Python. On macOS, `brew install opencascade python` is enough.

## Build and test

```sh
cmake -B build
cmake --build build -j
cd build && ctest
```

GoogleTest is downloaded if it is not installed. The tests of the Python module are part of `ctest` if you build it; you can also run them with `python3 python/test_adelaide.py`. For every push, [GitHub](.github/workflows/tests.yml) runs all of them on Ubuntu.

The [examples](examples) are in `build/examples`. All take `h` as their first argument, except `adaptive`: that takes the error that is allowed.

| Example | Input | Output |
| --- | --- | --- |
| `mesh1d` | A square with a hole as a 1D mesh | OBJ file |
| `faces` | A block with a hole, or a CAD file: `faces 0.5 part.brep` | OBJ file |
| `interfaces` | Layers and coated fibres: interfaces as lines in a 1D mesh | VTK file with `matID` |
| `grains` | A polycrystal: a loop around every grain | VTK file with `matID` |
| `solder` | Overlapping CAD faces, which it cuts and fuses first | VTK file with `matID` |
| `adaptive` | A square of two materials and a function that rises steeply in it | VTK file for each step |
| `tank` | Three surfaces given as functions: a wall with a window, and two domes | VTK file with `matID` |
| `composite` | A solid: the triangles of a block, coated balls and a void | VTK file with `matID` |

All but the first two also check, from the mesh alone, that it conforms to every interface and to the boundary.

## Performance

One core needs this long for a million triangles:

| | Seconds | Edge length | Inner points with six neighbours |
| --- | --- | --- | --- |
| Plane, constant `h` | 1.4 | 0.999 ± 0.015 `h` | 99.4 % |
| Plane, `h` varies steeply everywhere | 5 | 0.95 ± 0.10 `h` | |
| Curved surface, constant `h` | 4 to 5 | 0.99 ± 0.05 `h` | 93 to 95 % |

A million tetrahedra take 10 seconds and 200 MB of memory. Their edges have the length 1.04 ± 0.14 `h`, and the angles between their faces are 35° to 126° if the triangles of the surface are good. With `improvementRounds = 1` it is 6 seconds.

A Python function as `h` takes about 15 % longer than the same one in C++.

## Comparison with TetGen and Gmsh

![In how many CAD parts and STL files the smallest angle of the mesh is at least so large, with Adelaide, TetGen and Gmsh](docs/images/comparison.svg)

Adelaide, [TetGen](https://wias-berlin.de/software/index.jsp?id=TetGen) 1.6.0 and [Gmsh](https://gmsh.info) 5.0.0 have filled 4,679 solids with tetrahedra: CAD parts, STL files, and shapes made up to be hard. For each solid, all three got the same surface mesh, whose triangles had to stay as they are, and the same `h`. "Tuned" stands for the best settings that were found for the other two. A separate program has checked every mesh with exact numbers.

[`comparison`](comparison) has the results for every solid in [a data file](comparison/results.csv), and all scripts and details.

### Robustness of the three

| Not meshed right | Solids | Adelaide | TetGen | TetGen, tuned | Gmsh | Gmsh, tuned |
| --- | --: | --: | --: | --: | --: | --: |
| CAD parts | 1,631 | 0 | 16 (1.0 %) | 10 (0.6 %) | 26 (1.6 %) | 2 (0.1 %) |
| CAD parts, coarse triangles | 1,603 | 0 | 177 (11.0 %) | 111 (6.9 %) | 163 (10.2 %) | 134 (8.4 %) |
| STL files | 1,251 | 3 (0.2 %) | 74 (5.9 %) | 56 (4.5 %) | 117 (9.4 %) | 51 (4.1 %) |
| Made-up shapes | 194 | 0 | 27 (13.9 %) | 25 (12.9 %) | 16 (8.2 %) | 11 (5.7 %) |
| **All** | **4,679** | **3 (0.1 %)** | **294 (6.3 %)** | **202 (4.3 %)** | **322 (6.9 %)** | **198 (4.2 %)** |
| The surface is not the same |  | 2 | 264 | 163 | 51 | 40 |
| Tetrahedra are flat or overlap |  | 0 | 0 | 0 | 179 | 120 |
| The mesher has given up |  | 0 | 28 | 35 | 1 | 9 |
| It has crashed |  | 0 | 1 | 0 | 63 | 11 |
| Not done after 5 minutes |  | 1 | 1 | 4 | 28 | 18 |

A mesh is right if its tetrahedra fill the solid without gaps or overlaps, and end exactly at the triangles that were given. Where the surface is not the same, TetGen and Gmsh have put new points on it.

Adelaide's three failures: two surfaces have points that are closer to each other than 10⁻¹² of their size, and it makes one point of them. TetGen has meshed these right. The third is a profile with thousands of long and very narrow triangles, which takes Adelaide too long. Nobody else has meshed that one right either.

### Shapes of the tetrahedra

|  | Tetrahedra | Below 10° | Below 20° | Above 150° | Smallest angle | Mean quality |
| --- | --: | --: | --: | --: | --: | --: |
| **1,588 CAD parts** |  |  |  |  |  |  |
| Adelaide | 41,426 | 200 | 675 | 184 | 16.3° | 0.81 |
| TetGen, tuned | 28,561 | 423 | 1,336 | 523 | 3.4° | 0.78 |
| Gmsh, tuned | 27,490 | 298 | 783 | 123 | 7.8° | 0.79 |
| **1,243 CAD parts, coarse triangles** |  |  |  |  |  |  |
| Adelaide | 12,614 | 652 | 1,924 | 564 | 3.3° | 0.50 |
| TetGen, tuned | 6,929 | 1,109 | 2,093 | 739 | 0.11° | 0.37 |
| Gmsh, tuned | 13,984 | 1,715 | 3,769 | 1,480 | 0.12° | 0.40 |
| **1,061 STL files** |  |  |  |  |  |  |
| Adelaide | 18,204 | 416 | 1,283 | 432 | 5.2° | 0.58 |
| TetGen, tuned | 10,901 | 1,004 | 1,970 | 854 | 0.34° | 0.46 |
| Gmsh, tuned | 17,916 | 1,247 | 2,708 | 1,095 | 0.35° | 0.50 |

These are the means of all solids that everyone has meshed right, only the smallest angle is the median. It is the smallest one between two faces of a tetrahedron in the whole mesh. The quality is 1 for a regular tetrahedron and 0 for a flat one.

![An LED, cut open, with the tetrahedra of Adelaide, TetGen and Gmsh](docs/images/led.svg)

The model of this LED is from the [KiCad library](https://gitlab.com/kicad/libraries/kicad-packages3D), by the KiCad Community. Both it and the picture have the licence [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

### What to keep in mind

- **Adelaide knew some of the solids.** It was developed with 564 of them. At the first attempt, it failed on 4 of the other 4,115. One of these problems is solved now, the other three are those above. Later, 621 of the solids helped to improve the shapes, which are just as good on the others.
- **It makes more tetrahedra** than TetGen: 1.5 times as many on the CAD parts, 1.8 with coarse triangles and 1.7 on the STL files. Compared with Gmsh, it is 1.5, 0.9 and 1.0. Away from small triangles its tetrahedra grow more slowly.
- **It is not always the best.** On the CAD parts, Gmsh leaves a third fewer angles above 150°. On more than one in four solids, the mean quality of its mesh is higher.
- **The made-up shapes** are mostly from its own tests.
- **Time was not measured.**

## Licence

[MIT](LICENSE), apart from the [picture of the LED](#shapes-of-the-tetrahedra).
