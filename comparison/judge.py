"""Judges a mesh of tetrahedra that was made from the surface mesh of a solid.

The judge knows nothing about any mesher. The verdict is exact: no rounding error plays a part.

    good             fills the solid, and its surface is the given one, triangle by triangle
    surface changed  fills a solid, but with other triangles or points on the surface
    bad mesh         has flat, inverted or overlapping tetrahedra
    no mesh          has no tetrahedra
"""
import math
from fractions import Fraction

import numpy as np

# The faces of a tetrahedron, seen from outside. Two of them meet at each of the six edges.
FACES = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
PAIRS = [(i, j) for i in range(4) for j in range(i)]


def judge(surface_points, triangles, points, tets):
    """The verdict on a mesh, and its measures.

    The surface has to be closed, without crossings, and its triangles have to look outwards.
    """
    points, tets = np.asarray(points, float), np.asarray(tets, np.int64)
    if len(tets) == 0:
        return {"outcome": "no mesh"}
    sign = signs(points, tets)
    if (sign < 0).sum() > (sign > 0).sum():  # the other custom for the order of the corners
        tets, sign = tets[:, [0, 2, 1, 3]], -sign

    # Each face as one number. The same face, seen from the other side, has another number.
    faces = np.concatenate([tets[:, list(f)] for f in FACES])
    front, back = code(faces), code(faces[:, [0, 2, 1]])
    is_joined = len(np.unique(front)) == len(front)  # at most one tetrahedron at each side
    border = faces[~np.isin(front, back)]

    # A given point is found by its coordinates, which have to be the same to the last bit.
    number = {p.tobytes(): i for i, p in enumerate(np.asarray(surface_points, float) + 0.0)}
    given = np.array([number.get(p.tobytes(), -1) for p in points + 0.0], np.int64)[border]
    wanted, got = code(np.asarray(triangles, np.int64)), code(given[(given >= 0).all(axis=1)])
    lost = int((~np.isin(wanted, got)).sum())
    added = len(border) - int(np.isin(got, wanted).sum())

    # Tetrahedra that are the right way round, joined face to face, with the surface as their
    # border, fill the solid exactly once: a point is in as many of them as the border winds
    # around it.
    result = {
        "outcome": "good",
        "tets": len(tets),
        "inverted": int((sign < 0).sum()),
        "flat": int((sign == 0).sum()),
        "lost_triangles": lost,
        "new_triangles": added,
    }
    if result["inverted"] or result["flat"] or not is_joined:
        result["outcome"] = "bad mesh"
    elif lost or added:
        result["outcome"] = "surface changed"
    return {**result, **measures(points, tets[sign > 0])}


def signs(points, tets):
    """The sign of the volume of each tetrahedron. Unsure ones are computed with fractions."""
    a, b, c, d = (points[tets[:, i]] for i in range(4))
    u, v, w = b - a, c - a, d - a
    volume = np.einsum("ij,ij->i", u, np.cross(v, w))
    plus, minus = v[:, [1, 2, 0]] * w[:, [2, 0, 1]], v[:, [2, 0, 1]] * w[:, [1, 2, 0]]
    size = np.einsum("ij,ij->i", np.abs(u), np.abs(plus) + np.abs(minus))
    sign = np.sign(volume).astype(int)
    is_sure = (np.abs(volume) > 1e-15 * size) & np.isfinite(volume) & (size > 1e-290)
    for t in np.nonzero(~is_sure)[0]:
        p = exact(points[tets[t]])
        exact_volume = dot(p[1], cross(p[2], p[3]))
        sign[t] = (exact_volume > 0) - (exact_volume < 0)
    return sign


def code(faces):
    """One number for each oriented triangle, whichever of its corners comes first."""
    first = np.argmin(faces, axis=1)
    rows = np.arange(len(faces))
    a, b, c = (faces[rows, (first + k) % 3] for k in range(3))
    n = 1 << 21
    if len(faces) and faces.max() >= n:
        raise ValueError("too many points")
    return (a * n + b) * n + c


def measures(points, tets):
    """How good the shapes of the tetrahedra are."""
    p = points[tets]
    angles, quality, is_sure = shapes(p)
    for t in np.nonzero(~is_sure)[0]:
        angles[t], quality[t] = exact_shape(p[t])
    low, high = angles.min(axis=1), angles.max(axis=1)
    return {
        "smallest_angle": low.min(),
        "largest_angle": high.max(),
        "mean_smallest_angle": low.mean(),
        **{f"below_{limit}": int((low < limit).sum()) for limit in (5, 10, 20, 30)},
        **{f"above_{limit}": int((high > limit).sum()) for limit in (150, 170)},
        "mean_quality": quality.mean(),
    }


def shapes(p):
    """For each tetrahedron the six angles between its faces, in degrees, and its quality.

    The quality is three times the radius of the ball inside divided by that of the ball around it:
    1 for a regular tetrahedron, 0 for a flat one. The third result says which ones are so flat or
    thin that rounding errors would matter.
    """
    with np.errstate(all="ignore"):
        normals = [np.cross(p[:, f[1]] - p[:, f[0]], p[:, f[2]] - p[:, f[0]]) for f in FACES]
        areas = [np.linalg.norm(n, axis=1) for n in normals]
        units = [n / a[:, None] for n, a in zip(normals, areas)]
        sines = [np.linalg.norm(np.cross(units[i], units[j]), axis=1) for i, j in PAIRS]
        cosines = [-np.einsum("ij,ij->i", units[i], units[j]) for i, j in PAIRS]
        angles = np.degrees(np.arctan2(np.stack(sines, axis=1), np.stack(cosines, axis=1)))
        a, b, c = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
        volume = np.abs(np.einsum("ij,ij->i", a, np.cross(b, c)))
        aa, bb, cc = (np.einsum("ij,ij->i", x, x)[:, None] for x in (a, b, c))
        ball = np.linalg.norm(aa * np.cross(b, c) + bb * np.cross(c, a) + cc * np.cross(a, b), axis=1)
        quality = 6 * volume**2 / (sum(areas) * ball)
        longest = np.max([np.linalg.norm(x, axis=1) for x in (a, b, c, b - a, c - b, a - c)], axis=0)
        is_thick = (volume > 1e-6 * longest**3) & (np.min(areas, axis=0) > 1e-6 * longest**2)
    return angles, quality, is_thick & (longest > 1e-90)


def exact_shape(corners):
    """The same for one tetrahedron, however flat or thin it is."""
    p = exact(corners)
    normals = [cross(minus(p[g], p[f]), minus(p[h], p[f])) for f, g, h in FACES]
    angles = []
    for i, j in PAIRS:
        product = dot(normals[i], normals[i]) * dot(normals[j], normals[j])
        if root(product) == 0:
            angles.append(0.0)
            continue
        across = cross(normals[i], normals[j])
        cosine = -float(dot(normals[i], normals[j]) / Fraction(root(product)))
        angles.append(math.degrees(math.atan2(root(dot(across, across) / product), cosine)))
    a, b, c = p[1:]
    volume = dot(a, cross(b, c))
    ball = [
        dot(a, a) * x + dot(b, b) * y + dot(c, c) * z
        for x, y, z in zip(cross(b, c), cross(c, a), cross(a, b))
    ]
    area = sum(Fraction(root(dot(n, n))) for n in normals)
    return angles, float(6 * volume**2 / (area * Fraction(root(dot(ball, ball)))))


def exact(corners):
    """The corners as fractions, moved to the first one and scaled to the size 1."""
    p = [[Fraction(float(x)) for x in corner] for corner in corners]
    size = max(abs(x - y) for corner in p for x, y in zip(corner, p[0])) or 1
    return [[(x - y) / size for x, y in zip(corner, p[0])] for corner in p]


def minus(u, v):
    return [x - y for x, y in zip(u, v)]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def cross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def root(x):
    """The square root of a fraction that may be too small for a double."""
    if x <= 0:
        return 0.0
    shift = (x.numerator.bit_length() - x.denominator.bit_length()) // 2
    return math.ldexp(math.sqrt(float(x / Fraction(4) ** shift)), shift)
