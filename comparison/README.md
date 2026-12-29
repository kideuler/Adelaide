# Comparison with TetGen and Gmsh

The most important results are in the [README](../README.md#comparison-with-tetgen-and-gmsh) of the library. Here is how they came about. All numbers are in [`results.csv`](results.csv).

## The task

Each mesher gets the same closed surface mesh, with the same coordinates to the last bit, and the same length `h` for the edges of the tetrahedra. It has to fill the solid with tetrahedra, and every triangle of the surface has to stay as it is. `h` belongs to the solid: with it, 3,000 regular triangles would have the area of the surface.

| | Version | Settings |
| --- | --- | --- |
| Adelaide | 0.6.6 | none |
| TetGen | 1.6.0, from conda-forge | `-pYq` and the largest volume of a tetrahedron |
| TetGen, tuned | | `-pY/2/2q1.4o/140` and the largest volume |
| Gmsh | 5.0.0, from PyPI | `Mesh.MeshSizeMax` = `h` |
| Gmsh, tuned | | also `Mesh.Algorithm3D` = 1 (Delaunay), `Mesh.OptimizeNetgen` = 1, `Mesh.MeshSizeFactor` = 0.73 |

These were the newest versions in December 2026. The tuned settings are the best of 22 that were tried for TetGen, and of 14 for Gmsh, on some of the solids.

- **TetGen has no setting for `h`,** only one for the largest volume. This is 1.7 times that of a regular tetrahedron with the edge length `h`. Then the edges in a large solid are about as long as `h`.
- **`/2/2` after `-Y`** is only in the source code of TetGen, not in its help. It chooses the second of its two ways to add points inside. With the first one, 291 of 4,669 solids are not meshed right instead of 195, and the shapes are the same.
- **Gmsh gets the triangles as a discrete surface.** So it does not make its own.
- **Two more of its algorithms** ran on a part of the solids: the parallel one (`gmsh-parallel`), which is also the one that Gmsh uses without any settings, and HXT (`gmsh-hxt`).

A mesh may take 5 minutes of computing time and 12 GB of memory. Each one is made in a process of its own, because some of them crash.

## The solids

| In `results.csv` | Solids | |
| --- | --: | --- |
| `cad` | 1,631 | Real CAD parts from the library of KiCad: housings, connectors, sockets and so on. Adelaide has made the triangles from the CAD faces, with edges as long as `h`. |
| `tessellated` | 1,603 | The same parts, with the triangles that Open CASCADE makes for STL files. There are only as many as the shape needs, and most of them are long and thin. |
| `stl` | 1,251 | Surface files from all kinds of places: parts of robots, furniture, tools, scans, random shapes, and test files of other meshers. |
| `hard` | 194 | Made up to be hard: twisted prisms that need points inside, notches that nearly meet, plates as thin as 1/10,000 of their width, planes with a thousand needles, very narrow polyhedra. |

Every solid is one closed surface that does not cross itself, by the exact tests of CGAL. Of a CAD part, that is the outer surface of its largest solid, and of a file its largest closed part. Everything else was left out, because nobody could mesh it right. If two files had the same shape, one of them was left out, too.

The models have different licences, so they are not here, only their names:

- **CAD parts:** the STEP files of [kicad-packages3d](https://gitlab.com/kicad/libraries/kicad-packages3D) 7.0.11. The LED in the picture is one of them. Most of them have the licence CC BY-SA 4.0 with an exception for what is designed with them, a few the GPL. The LED is by the KiCad Community and has the first one, and so does the picture.
- **Surface files:** the Python packages example-robot-data 6.0.0 (234 solids), rtb-data 2.0.1 (169), robosuite 1.5.2 (162), dm-control 1.0.54 (113), robosuite-models 1.0.0 (109), pybullet 3.2.7 (94, and every tenth of its random objects, 99), metaworld 3.1.2 (93), gymnasium-robotics 1.4.3 (66) and pyvista 0.49.3 (3), and the examples of CGAL 5.6 (75), OpenFOAM 1912 (26), assimp 5.3.1 (5) and OpenSCAD 2021.01 (3).

## The judge

`judge.py` looks at the points and tetrahedra of a mesh, and knows nothing about who has made it. Its verdict is exact, without rounding errors:

| `outcome` | |
| --- | --- |
| `good` | Every tetrahedron has a positive volume, they are joined face to face, and what is left over is exactly the given surface, triangle by triangle. This proves that they fill the solid once, without gaps. |
| `surface changed` | The tetrahedra are fine, but the surface has other points or other triangles. |
| `bad mesh` | Some tetrahedra are flat, the wrong way round, or overlap. |
| `no mesh` | The mesher has given up. |
| `crash` | Its process has crashed. |
| `time limit` | It was not done after 5 minutes. |

The other columns are counts of tetrahedra, and angles between two faces of a tetrahedron in degrees. `below_10` is the number of tetrahedra with an angle below 10°, and `above_150` of those with one above 150°. `mean_quality` is the mean of three times the radius of the ball inside a tetrahedron, divided by that of the ball around it. This is 1 for a regular one and 0 for a flat one.

## The results

How many solids were not meshed right, and why, is in the [README](../README.md#robustness-of-the-three). Here are the shapes with all settings. As there, only solids count that all five have meshed right. The numbers of tetrahedra are means of these solids, the smallest angle is the median.

|  | Tetrahedra | Below 10° | Below 20° | Above 150° | Smallest angle | Mean quality |
| --- | --: | --: | --: | --: | --: | --: |
| **1,588 CAD parts** |  |  |  |  |  |  |
| Adelaide | 41,426 | 200 | 675 | 184 | 16.3° | 0.81 |
| TetGen | 25,355 | 479 | 1,529 | 563 | 1.6° | 0.75 |
| TetGen, tuned | 28,561 | 423 | 1,336 | 523 | 3.4° | 0.78 |
| Gmsh | 25,989 | 276 | 1,323 | 291 | 6.2° | 0.72 |
| Gmsh, tuned | 27,490 | 298 | 783 | 123 | 7.8° | 0.79 |
| **1,243 CAD parts, coarse triangles** |  |  |  |  |  |  |
| Adelaide | 12,614 | 652 | 1,924 | 564 | 3.3° | 0.50 |
| TetGen | 5,872 | 1,139 | 2,096 | 717 | 0.086° | 0.35 |
| TetGen, tuned | 6,929 | 1,109 | 2,093 | 739 | 0.11° | 0.37 |
| Gmsh | 9,512 | 1,623 | 3,332 | 1,264 | 0.03° | 0.39 |
| Gmsh, tuned | 13,984 | 1,715 | 3,769 | 1,480 | 0.12° | 0.40 |
| **1,061 STL files** |  |  |  |  |  |  |
| Adelaide | 18,204 | 416 | 1,283 | 432 | 5.2° | 0.58 |
| TetGen | 9,577 | 1,068 | 1,987 | 874 | 0.22° | 0.45 |
| TetGen, tuned | 10,901 | 1,004 | 1,970 | 854 | 0.34° | 0.46 |
| Gmsh | 15,098 | 991 | 2,458 | 880 | 0.1° | 0.49 |
| Gmsh, tuned | 17,916 | 1,247 | 2,708 | 1,095 | 0.35° | 0.50 |
| **155 made-up shapes** |  |  |  |  |  |  |
| Adelaide | 3,871 | 289 | 368 | 250 | 3.6° | 0.33 |
| TetGen | 1,530 | 376 | 453 | 363 | 0.54° | 0.27 |
| TetGen, tuned | 1,888 | 540 | 676 | 543 | 0.67° | 0.27 |
| Gmsh | 5,731 | 760 | 1,432 | 938 | 0.024° | 0.31 |
| Gmsh, tuned | 1,909 | 537 | 687 | 504 | 0.71° | 0.28 |

On so many solids Adelaide is better than another mesher, about equal (within 1 %), or worse:

| Smallest angle | CAD parts | CAD parts, coarse triangles | STL files | Made-up shapes |
| --- | --: | --: | --: | --: |
| TetGen | 1,612 / 1 / 2 | 1,422 / 2 / 2 | 1,143 / 22 / 10 | 133 / 28 / 6 |
| TetGen, tuned | 1,619 / 2 / 0 | 1,490 / 1 / 1 | 1,157 / 26 / 10 | 126 / 35 / 8 |
| Gmsh | 1,580 / 19 / 6 | 1,438 / 1 / 1 | 1,122 / 8 / 3 | 175 / 2 / 1 |
| Gmsh, tuned | 1,559 / 54 / 16 | 1,451 / 17 / 1 | 1,145 / 39 / 15 | 119 / 51 / 13 |

| Mean quality | CAD parts | CAD parts, coarse triangles | STL files | Made-up shapes |
| --- | --: | --: | --: | --: |
| TetGen | 1,366 / 141 / 108 | 1,225 / 25 / 176 | 993 / 50 / 132 | 98 / 32 / 37 |
| TetGen, tuned | 1,338 / 153 / 130 | 1,200 / 53 / 239 | 1,004 / 50 / 139 | 104 / 29 / 36 |
| Gmsh | 1,574 / 11 / 20 | 1,253 / 28 / 159 | 992 / 10 / 131 | 115 / 3 / 60 |
| Gmsh, tuned | 951 / 390 / 288 | 1,095 / 47 / 327 | 705 / 122 / 372 | 81 / 44 / 58 |

`gmsh-parallel` has meshed 279 of 297 solids right, `gmsh-tuned` 285 of the same ones, and `gmsh-hxt` 278 of 294.

## How fair is this?

- **Adelaide was developed with some of the solids.** These are 564 of them. It had never seen the 4,115 others. The rows with `adelaide-0.6.0` are its first attempt at all solids. Of the 564 all were meshed right, of the 4,115 others all but 4. Those with `adelaide` belong to version 0.6.6. In between, one of these four problems was solved, and the shapes were improved with the help of 621 solids: half of the 564, the 126 in which 0.6.0 had left an angle below 0.0001°, 200 of the CAD parts, and 26 others. On the other 3,800 solids, which were never used, the shapes are just as good: the medians of the smallest angles are 16.0° on the CAD parts, 3.3° with coarse triangles and 5.5° on the STL files.
- **The made-up solids** are mostly from Adelaide's own tests, so they are not a fair choice. They show what kind of shape is hard for a mesher.
- **The triangles of `cad`** are from Adelaide. But all three get the same ones, and their job only begins there.
- **A solid counts only once** in the table of the shapes, however large it is, and only if all of them have meshed it right.
- **Other settings can help in a single case.** Of 24 solids that the tuned Gmsh had not meshed right, its parallel algorithm did 13, but it failed on others instead. Four more settings solved 1 to 7 of them.
- **The number of tetrahedra differs.** Away from small triangles, the edges of Adelaide's tetrahedra grow more slowly than with the others. So there are more of them, and most are good ones. That is why the tables show how many bad ones there are, and not their share.
- **Time was not measured.**

## Doing it again

In this folder, on Ubuntu 24.04 with the packages libocct-data-exchange-dev, libtbb-dev, libcgal-dev, python3-dev and python3-venv:

```sh
# Adelaide, its Python module and Google Test
cmake -S .. -B build -DADELAIDE_BUILD_PYTHON=ON -DADELAIDE_SET_PYTHONPATH=OFF
cmake --build build -j4 --target adelaide adelaide_python gtest

# The programs that make the solids
occt="-lTKSTEP -lTKSTEPAttr -lTKSTEP209 -lTKSTEPBase -lTKXSBase -lTKMesh -lTKTopAlgo -lTKBRep
      -lTKGeomAlgo -lTKGeomBase -lTKG3d -lTKG2d -lTKMath -lTKernel -lTKShHealing -lTKBO -lTKPrim"
g++ -std=c++17 -O2 -I../include -I/usr/include/opencascade solids/cad.cpp build/libadelaide.a $occt -o build/cad
g++ -std=c++17 -O2 -I../include -I../src -I../tests -Ibuild/_deps/googletest-src/googletest/include \
    solids/made.cpp build/libadelaide.a build/lib/libgtest.a $occt -o build/made
g++ -std=c++17 -O2 -frounding-math solids/clean.cpp -lgmp -lmpfr -o build/clean

# The solids, one line for each
mkdir surfaces
for part in packages3d/*/*.step; do build/cad "$part" surfaces "$(basename "$part" .step)"; done > all.txt
python3 -m venv build/venv
. build/venv/bin/activate
pip install trimesh scipy networkx gmsh==5.0.0
python solids/files.py surfaces models/*.stl >> all.txt
build/made surfaces >> all.txt
build/clean < all.txt > solids.txt

# All meshers on all solids. If this stops, it goes on where it was. `tetgen` has to be in the PATH.
export PYTHONPATH=build/python
python run.py solids.txt results.csv

# The tables and the chart
python report.py results.csv ../docs/images/comparison.svg
```

`WORKERS` in the environment is the number of meshes at the same time, `LIMIT` the computing time for one of them in seconds.

Two things were a little different here. The CAD parts went through a text file before they got their triangles, so the last digits of their points are others. And `h` was that of all surfaces of a part, also of those around holes inside, which a few of them have.
