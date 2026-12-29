"""The largest closed part of each surface file (STL, OBJ, OFF ...) as a surface mesh.

    python files.py FOLDER MODEL.stl ... > SOLIDS.txt

Points with the same coordinates become one, triangles that are there twice or have no area go, and
all triangles are turned outwards. This needs the packages trimesh, numpy and scipy.
"""
import os
import sys

import numpy as np
import trimesh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

AREA = 0.433 * 3000  # of all triangles, compared to h²


def components(pairs, count):
    pairs = np.asarray(pairs).reshape(-1, 2)
    ones = np.ones(len(pairs), bool)
    graph = coo_matrix((ones, (pairs[:, 0], pairs[:, 1])), (count, count))
    return connected_components(graph, directed=False)


def edges_of(triangles):
    """The edges of all triangles, and the triangle that each belongs to."""
    edges = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    return edges, np.tile(np.arange(len(triangles)), 3)


def turned(triangles):
    """The triangles of one closed surface, all seen from the same side, or None."""
    edges, owner = edges_of(triangles)
    order = np.lexsort((edges.max(1), edges.min(1)))
    first, second = order[0::2], order[1::2]  # the two at each edge
    is_other = edges[first, 0] == edges[second, 0]  # one of these two has to be turned
    # Each triangle is there twice: as it is, and turned.
    n = len(triangles)
    s, t = owner[first], owner[second]
    pairs = [(s, t + n * is_other), (s + n, t + n * ~is_other)]
    count, label = components(np.concatenate([np.stack(p, 1) for p in pairs]), 2 * n)
    if count != 2:
        return None  # it has only one side
    result = triangles.copy()
    result[label[:n] != label[0]] = result[label[:n] != label[0]][:, [0, 2, 1]]
    return result


def largest_part(points, triangles):
    points, back = np.unique(np.asarray(points, float) + 0.0, axis=0, return_inverse=True)
    triangles = back.reshape(-1)[np.asarray(triangles)]
    a, b, c = triangles.T
    triangles = triangles[(a != b) & (b != c) & (c != a)]
    triangles = triangles[np.unique(np.sort(triangles, 1), axis=0, return_index=True)[1]]
    edges, owner = edges_of(triangles)
    _, edge, count = np.unique(np.sort(edges, 1), axis=0, return_inverse=True, return_counts=True)
    n = len(triangles)
    _, label = components(np.stack([owner, n + edge.reshape(-1)], 1), n + len(count))
    size = np.bincount(label[:n])
    size[label[n:][count != 2]] = 0  # not closed
    if size.max() < 4:
        return None
    triangles = turned(triangles[label[:n] == size.argmax()])
    if triangles is None:
        return None
    used, triangles = np.unique(triangles, return_inverse=True)
    points, triangles = points[used], triangles.reshape(-1, 3)
    p = points - points.mean(0)
    a, b, c = triangles.T
    if np.einsum("ij,ij->", p[a], np.cross(p[b], p[c])) < 0:
        triangles = triangles[:, [0, 2, 1]]
    return points, triangles


def write(path, points, triangles):
    with open(path, "w") as file:
        file.write(f"OFF\n{len(points)} {len(triangles)} 0\n")
        file.writelines("%.17g %.17g %.17g\n" % tuple(p) for p in points.tolist())
        file.writelines("3 %d %d %d\n" % tuple(t) for t in triangles.tolist())


def main(folder, *models):
    for model in models:
        name = os.path.splitext(os.path.basename(model))[0].replace(" ", "_")
        mesh = trimesh.load(model, force="mesh", process=False)
        part = largest_part(mesh.vertices, mesh.faces) if len(mesh.faces) else None
        if part is None:
            print(f"{model}: no closed part", file=sys.stderr)
            continue
        points, triangles = part
        path = f"{folder}/{name}.off"
        write(path, points, triangles)
        a, b, c = (points[triangles[:, i]] for i in range(3))
        area = np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2
        print("stl", name, path, repr(float((area / AREA) ** 0.5)))


if __name__ == "__main__":
    main(*sys.argv[1:])
