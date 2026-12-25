"""Tests of the Python module. NumPy is tested too if it is there."""
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import adelaide

try:
    import numpy as np
except ImportError:
    np = None

HERE = Path(__file__).parent


def square(h):
    """The boundary of a square with sides of 1, in pieces that are at most h long."""
    boundary = adelaide.Mesh1D(points=[(0, 0), (1, 0), (1, 1), (0, 1)],
                               segments=[(0, 1), (1, 2), (2, 3), (3, 0)])
    return adelaide.splitLongSegments(boundary, h)


def area(mesh, matID=None):
    """Of all triangles, or of those with this matID."""
    points = list(mesh.points)
    total = 0
    for triangle, material in zip(mesh.triangles, mesh.matID):
        if matID in (None, material):
            a, b, c = (points[v] for v in triangle)
            total += ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)) / 2
    return total


class Triangulate(unittest.TestCase):
    def test_number(self):
        mesh = adelaide.triangulate(square(0.1), 0.1)
        self.assertAlmostEqual(area(mesh), 1)
        self.assertGreater(len(mesh.triangles), 200)
        self.assertLess(len(mesh.triangles), 300)
        self.assertEqual(len(mesh.matID), len(mesh.triangles))
        self.assertEqual(len(mesh.source), len(mesh.points))
        self.assertEqual(list(mesh.h), [0.1] * len(mesh.points))
        self.assertEqual(mesh.points[1], (1, 0, 0))
        self.assertEqual(mesh.segments[0].a, 0)

    def test_lambda(self):
        def size(x):
            return 0.02 + 0.2 * x

        functions = [lambda x, y: size(x), lambda x, y, z: size(x), lambda p: size(p.x)]
        meshes = [adelaide.triangulate(square(h), h) for h in functions]
        for mesh in meshes:
            self.assertAlmostEqual(area(mesh), 1)
            self.assertEqual(list(mesh.triangles), list(meshes[0].triangles))
            for p, h in zip(mesh.points, mesh.h):
                self.assertAlmostEqual(h, size(p.x))

    def test_wrong_lambda(self):
        for h, error in [(lambda x, y: 1 / 0, ZeroDivisionError),
                         (lambda x, y: "0.1", TypeError),
                         (lambda: 0.1, TypeError),
                         (lambda x, y: -1, adelaide.Error)]:
            with self.assertRaises(error):
                adelaide.triangulate(square(0.1), h)

    def test_materials(self):
        line = (0, 2, 0, 0, 7, 8)  # a, b, edge, w, matLeft, matRight: a diagonal of the square
        boundary = square(1)
        boundary = adelaide.Mesh1D(boundary.points, [*boundary.segments, line])
        mesh = adelaide.triangulate(adelaide.splitLongSegments(boundary, 0.1), 0.1)
        self.assertAlmostEqual(area(mesh, 7), 0.5)
        self.assertAlmostEqual(area(mesh, 8), 0.5)

    def test_interpolate(self):
        mesh = adelaide.triangulate(square(0.1), 0.1)
        f = adelaide.interpolate(mesh, [p.x + 2 * p.y for p in mesh.points])
        self.assertAlmostEqual(f(0.3, 0.4), 1.1)
        h = adelaide.interpolate(mesh, [0.02 if p.x == 0 else 0.1 for p in mesh.points])
        finer = adelaide.triangulate(square(h), h)
        self.assertGreater(len(finer.triangles), 2 * len(mesh.triangles))

    def test_options(self):
        def jump(x, y):
            return 0.01 if x < 0.1 else 0.1

        steep = adelaide.triangulate(square(jump), jump)
        gentle = adelaide.triangulate(square(jump), jump, maxGrowth=1.1)
        self.assertGreater(len(gentle.triangles), len(steep.triangles))

        clockwise = adelaide.Mesh1D(square(1).points, [(0, 3), (3, 2), (2, 1), (1, 0)])
        with self.assertRaises(adelaide.Error):
            adelaide.triangulate(clockwise, 1, normal=(0, 0, 1))
        self.assertAlmostEqual(area(adelaide.triangulate(clockwise, 1, interior="EvenOdd")), 1)

    def test_error(self):
        crossing = adelaide.Mesh1D(square(1).points, [(0, 2, 10), (2, 1, 11), (1, 3, 12), (3, 0, 13)])
        with self.assertRaises(adelaide.Error) as caught:
            adelaide.triangulate(crossing, 1)
        self.assertEqual(caught.exception.code, "Crossing")
        self.assertEqual(sorted(caught.exception.edges), [10, 12])
        self.assertIn("crosses", str(caught.exception))

    @unittest.skipUnless(hasattr(adelaide, "readFaces"), "built without Open CASCADE")
    def test_faces(self):
        plate, disk = adelaide.readFaces(HERE / "plate.brep")
        mesh = adelaide.triangulate([(plate, 1), (disk, 2)], 0.05)
        self.assertAlmostEqual(area(mesh), 4)
        self.assertAlmostEqual(area(mesh, 2), math.pi / 4, 2)
        self.assertAlmostEqual(area(adelaide.triangulate(disk, 0.05)), math.pi / 4, 2)
        circle = adelaide.sampleFaces(disk, lambda p: 0.1)
        self.assertEqual(len(circle.points), math.ceil(math.pi / 0.1))
        with self.assertRaises(FileNotFoundError):
            adelaide.readFaces("nothing.brep")

    @unittest.skipUnless(hasattr(adelaide, "readFaces"), "built without Open CASCADE")
    def test_faces_from_iterators(self):
        def disk():
            yield adelaide.readFaces(HERE / "plate.brep")[1]  # nothing else holds this face
            yield 7

        for _ in range(10):
            mesh = adelaide.triangulate(iter([disk()]), 0.3)
            self.assertEqual(set(mesh.matID), {7})
            self.assertGreater(area(mesh), 0.7)


class Arrays(unittest.TestCase):
    def setUp(self):
        self.mesh = adelaide.triangulate(square(0.2), 0.2)

    def test_list(self):
        triangles = list(self.mesh.triangles)
        self.assertEqual(len(self.mesh.triangles), len(triangles))
        self.assertEqual(self.mesh.triangles[-1], triangles[-1])
        self.assertEqual(self.mesh.triangles[2:4], triangles[2:4])
        with self.assertRaises(IndexError):
            self.mesh.triangles[len(triangles)]

    def test_buffer(self):
        view = memoryview(self.mesh.triangles)
        self.assertEqual(view.shape, (len(self.mesh.triangles), 3))
        self.assertEqual([tuple(row) for row in view.tolist()], list(self.mesh.triangles))

    @unittest.skipUnless(np, "needs NumPy")
    def test_to_numpy(self):
        for name, columns, kind in [("points", 3, np.float64), ("triangles", 3, np.int32),
                                    ("segments", 6, np.int32), ("matID", None, np.int32),
                                    ("source", None, np.int32), ("h", None, np.float64)]:
            values = getattr(self.mesh, name)
            array = np.array(values)
            self.assertEqual(array.shape, (len(values), columns) if columns else (len(values),))
            self.assertEqual(array.dtype, kind)
            self.assertTrue((array == list(values)).all())
        array[0] = 5  # a copy, so it can be changed

        points = np.asarray(self.mesh.points)  # not a copy, but it stays when the mesh goes
        copy = points.copy()
        del self.mesh
        self.assertTrue((points == copy).all())

    @unittest.skipUnless(np, "needs NumPy")
    def test_from_numpy(self):
        boundary = square(0.2)
        same = adelaide.Mesh1D(np.array(boundary.points), np.array(boundary.segments))
        self.assertEqual(list(same.points), list(boundary.points))
        self.assertEqual(list(same.segments), list(boundary.segments))
        h = adelaide.interpolate(self.mesh, 0.5 * np.array(self.mesh.h))
        self.assertAlmostEqual(h(0.5, 0.5), 0.1)


@unittest.skipUnless(sys.platform != "win32", "only for the shells of Unix")
class PythonPath(unittest.TestCase):
    def test_append(self):
        with tempfile.TemporaryDirectory() as home:
            environment = {"HOME": home, "SHELL": "/bin/sh", "PYTHONPATH": "/old"}
            for folder in ["/build", "/install it"]:  # the second one takes the place of the first
                subprocess.run([sys.executable, HERE / "pythonpath.py", folder], env=environment,
                               stdout=subprocess.DEVNULL, check=True)
            path = subprocess.check_output(["/bin/sh", "-c", '. ~/.profile; echo "$PYTHONPATH"'],
                                           env=environment, text=True)
        self.assertEqual(path, "/old:/install it\n")


if __name__ == "__main__":
    unittest.main()
