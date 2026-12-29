"""Meshes many solids with Adelaide, TetGen and Gmsh, and writes down what the judge says.

    python run.py SOLIDS.txt RESULTS.csv [MESHER ...]

SOLIDS.txt has one line for each solid: SET NAME SURFACE.off H, with the wanted length H of the
edges. All meshers get the same points, triangles and H. What is in RESULTS.csv already is not done
again. This needs the Python packages adelaide, gmsh and numpy, and the program tetgen on the PATH.
"""
import csv
import json
import os
import resource
import signal
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from threading import Lock

import numpy as np

from judge import judge

WORKERS = int(os.environ.get("WORKERS", os.cpu_count()))
LIMIT = int(os.environ.get("LIMIT", 300))  # for one mesh, in seconds of computing time
MEMORY = 12 << 30  # for one mesh, in bytes

COLUMNS = (
    "set solid h triangles mesher outcome tets smallest_angle largest_angle mean_smallest_angle "
    "below_5 below_10 below_20 below_30 above_150 above_170 mean_quality "
    "inverted flat lost_triangles new_triangles"
).split()


def with_adelaide(points, triangles, h, file):
    import adelaide

    mesh = adelaide.tetrahedralize(adelaide.Mesh2D(points, triangles), h)
    return np.array(mesh.points), np.array(mesh.tets)


def with_gmsh(**options):
    """Gmsh gets the triangles as a discrete surface, so it keeps them."""

    def run(points, triangles, h, file):
        import gmsh

        gmsh.initialize()
        gmsh.option.setNumber("General.Verbosity", 2)
        gmsh.model.addDiscreteEntity(2, 1)
        gmsh.model.mesh.addNodes(2, 1, np.arange(1, len(points) + 1), points.ravel())
        gmsh.model.mesh.addElementsByType(1, 2, [], triangles.ravel() + 1)
        gmsh.model.geo.addSurfaceLoop([1], 1)
        gmsh.model.geo.addVolume([1], 1)
        gmsh.model.geo.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax", h)
        for name, value in options.items():
            gmsh.option.setNumber("Mesh." + name, value)
        gmsh.model.mesh.generate(3)
        tags, coordinates, _ = gmsh.model.mesh.getNodes()
        number = np.zeros(int(tags.max()) + 1, int)
        number[tags] = np.arange(len(tags))
        _, corners = gmsh.model.mesh.getElementsByType(4)
        return coordinates.reshape(-1, 3), number[corners].reshape(-1, 4)

    return run


def with_tetgen(switches):
    """TetGen keeps the triangles with -Y. No tetrahedron gets more than 1.7 times the volume of a
    regular one with the edge length h, which makes the edges about h long on average."""

    def run(points, triangles, h, file):
        with tempfile.TemporaryDirectory() as folder:
            os.symlink(os.path.abspath(file), folder + "/s.off")
            volume = 1.7 * h**3 / 72**0.5
            command = ["tetgen", f"-{switches}a{volume:.17g}zQ", "s.off"]
            done = subprocess.run(command, cwd=folder, capture_output=True, text=True)
            if done.returncode < 0:
                os.kill(os.getpid(), -done.returncode)  # crashed: so do we
            if done.returncode or not os.path.exists(folder + "/s.1.ele"):
                sys.exit((done.stdout + done.stderr).strip()[-300:] or "TetGen failed")
            return read_table(folder + "/s.1.node", 3, float), read_table(folder + "/s.1.ele", 4, int)

    return run


# The tuned settings were the best of 22 that were tried for TetGen and of 14 for Gmsh.
MESHERS = {
    "adelaide": with_adelaide,
    "tetgen": with_tetgen("pYq"),
    "tetgen-tuned": with_tetgen("pY/2/2q1.4o/140"),
    "gmsh": with_gmsh(),
    "gmsh-tuned": with_gmsh(Algorithm3D=1, OptimizeNetgen=1, MeshSizeFactor=0.73),
    "gmsh-parallel": with_gmsh(Algorithm3D=11, OptimizeNetgen=1, MeshSizeFactor=0.73),
    "gmsh-hxt": with_gmsh(Algorithm3D=10),
}


def read_table(path, columns, kind):
    with open(path) as file:
        count = int(file.readline().split()[0])
        rows = [file.readline().split()[1 : 1 + columns] for _ in range(count)]
    return np.array(rows, kind).reshape(count, columns)


def read_off(path):
    with open(path) as file:
        words = file.read().split()
    n, m = int(words[1]), int(words[2])
    points = np.array(words[4 : 4 + 3 * n], float).reshape(n, 3)
    triangles = np.array(words[4 + 3 * n : 4 + 3 * n + 4 * m], int).reshape(m, 4)[:, 1:]
    return points, triangles


def one_mesh(mesher, file, h, output):
    """Runs in a process of its own, because meshers may crash."""
    points, triangles = read_off(file)
    mesh = MESHERS[mesher](points, triangles, h, file)
    most = resource.getrlimit(resource.RLIMIT_CPU)[1]
    resource.setrlimit(resource.RLIMIT_CPU, (most, most))  # the judge may take longer
    result = judge(points, triangles, *mesh)
    with open(output, "w") as out:
        json.dump(result, out, default=lambda number: number.item())


def limit():
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
    most = resource.getrlimit(resource.RLIMIT_CPU)[1]
    resource.setrlimit(resource.RLIMIT_CPU, (LIMIT, most))


def in_a_process(mesher, file, h):
    with tempfile.TemporaryDirectory() as folder:
        output = folder + "/result.json"
        process = subprocess.Popen(
            [sys.executable, __file__, "--one", mesher, file, repr(h), output],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            env=dict(os.environ, OMP_NUM_THREADS="1", TMPDIR=folder),
            preexec_fn=limit,
        )
        code = process.wait()
        if code == 0:
            with open(output) as file:
                return json.load(file)
        if code == -signal.SIGXCPU:
            return {"outcome": "time limit"}
        return {"outcome": "crash" if code < 0 else "no mesh"}


def main(solids, results, *meshers):
    is_new = not os.path.exists(results)
    done = set()
    if not is_new:
        with open(results, newline="") as file:
            done = {(row["set"], row["solid"], row["mesher"]) for row in csv.DictReader(file)}
    with open(solids) as file:
        lines = [line.split() for line in file]
    jobs = [
        (group, name, file, float(h), mesher)
        for group, name, file, h in lines
        for mesher in meshers or MESHERS
        if (group, name, mesher) not in done
    ]
    lock = Lock()
    with open(results, "a", newline="") as out, ThreadPoolExecutor(WORKERS) as pool:
        table = csv.DictWriter(out, COLUMNS, extrasaction="ignore", lineterminator="\n")
        if is_new:
            table.writeheader()

        def do(job):
            group, name, file, h, mesher = job
            row = {"set": group, "solid": name, "h": h, "mesher": mesher}
            row["triangles"] = len(read_off(file)[1])
            row.update(in_a_process(mesher, file, h))
            with lock:
                table.writerow({k: short(v) for k, v in row.items()})
                out.flush()

        list(pool.map(do, jobs))


def short(value):
    return f"{value:.5g}" if isinstance(value, float) else value


if __name__ == "__main__":
    if sys.argv[1] == "--one":
        one_mesh(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5])
    else:
        main(*sys.argv[1:])
