# Advancing-Front Delaunay Triangulator

- **Input:** a target edge length `h`, constant or a function of the position, and a 1D mesh (points and segments), `TopoDS_Face`s, or surfaces that are given as functions. For a solid it is the mesh of its surface. Every region can have a material id.
- **Output:** vertices and triangles, counter-clockwise about the normal of the domain, or for a solid vertices and tetrahedra. Each of them has the material id of its region.

Sections 3 to 9 are about domains in a plane. Section 11 is about curved surfaces, which use the same parts. Section 12 is about solids, where the ideas are the same and the parts are new.

## 1. Approach

A valid constrained Delaunay triangulation (CDT) covers the domain at every step. The advancing front only decides *where* the next point goes. A Bowyer–Watson insertion then puts it there \[1\].

![The front at four moments](images/front.svg)

- **The front is implicit.** It is the set of edges that separate unfinished triangles from finished ones or from the boundary. It is read off the triangle states, so there is no front list, no front-intersection test, and no closing step that can fail.
- **The variant not used here** \[2\] grows triangles from the front into empty space. It needs intersection checks and a spatial search structure.

```
triangulate(faces, h):                              // CAD faces in one plane: src/occt.cpp
    if h is a function: h = limitSizes(h, faces)    // §3.3
    D = collect(faces, h)                           // §3.1, the edges of all faces, each of them once
    B = sample(D, h)                                // §3.1
    keepApart(B)                                    // §3.2: more points where a chord cuts something off
    keepAreas(B)                                    // §3.2: more points where a face would grow too much
    return fill(B, h)

triangulate(B, h):                                  // a 1D mesh: src/triangulate.cpp
    if h is a function: h = limitSizes(h, B)        // §3.3
    return fill(B, h)

fill(B, h):
    frame = toPlane(B, h)                           // §4, fills P[]
    buildCDT(B.segments)                            // §5, src/cdt.cpp
    carve()                                         // §6, src/cdt.cpp: the domain and its materials
    refine()                                        // §7, the advancing front, src/front.cpp
    optimise()                                      // §8, src/smooth.cpp
    return lift(frame)                              // §9
```

## 2. Conventions

After §4 everything is 2D. Lengths keep the unit of the input.

If `h` is a function, `h` stands for its value at the place in question, already lowered as in §3.3. Along an edge it is the mean of the two ends, and in a triangle the mean of the three corners.

```
vertex v      P[v] position;  v2t[v] some triangle using v
triangle t    v[0..2]  vertices, counter-clockwise
              n[0..2]  neighbour across edge i, or NONE
              s[0..2]  segment lying on edge i, or NONE
              mat      material id
              state    OPEN | DONE | FROZEN
edge i of t   opposite v[i], directed v[i+1] → v[i+2] (indices mod 3); t is on its left
segment s     a, b (vertices), edge (id of its curve), side (where the domain is, §3)
              matLeft, matRight (material ids on the left and on the right of a → b, 0 if not given)
```

```
turn(a,b,c,d)    > 0 if the direction c → d is to the left of a → b
orient(a,b,c)    = turn(a,b,a,c): > 0 if a, b, c turn left
incircle(t,x)    > 0 if x is strictly inside the circumcircle of t
newTri(a,b,c)    new triangle without neighbours, segments or material; sets v2t of a, b, c
sideOf(t,a,b)    the i for which edge i of t runs a → b
findEdge(a,b)    (t,i) whose edge i joins a and b in either direction, or NONE;
                 rotates around a starting at v2t[a], in both directions if it hits the hull
apex(t,i)        the vertex of t.n[i] that is not on edge i
```

The first three must return the exact sign. `src/predicates.cpp` follows Shewchuk \[4\]: a quick test with an error bound, and exact arithmetic if that cannot tell. That needs plain IEEE arithmetic, so the CMake target turns `-ffast-math` off, even if the project around it uses that. While the library runs, results are rounded to the nearest number and floating-point traps are off, whatever the caller has set. All other arithmetic is plain `double`.

New triangles reuse the slots of deleted ones, so the triangle array has no gaps.

Every loop that can take long calls `checkStop()` (`src/stop.hpp`) again and again. That looks at the clock now and then, and asks `Options::shouldStop` about ten times a second. A stop is an error like any other, so whatever catches errors to try something else must let this one pass.

| Constant | Value | Meaning |
| --- | --- | --- |
| `R_LIM` | √½ ≈ 0.7071 | largest circumradius of a DONE triangle, in units of `h` (equilateral: 0.577) |
| `CLEARANCE` | 0.4 | how close a new point may come to a segment, in units of `h` (§7.2) |
| `Options::smoothingSweeps` | 3 | smoothing sweeps; more change almost nothing |
| `Options::maxHalvings` | 20 | how often a piece of an OCC edge may be halved (§3.2) |
| `Options::planeTolerance` | 1e-3 | allowed out-of-plane distance, in units of `h`, or of the domain if that is smaller |
| `Options::maxTurn` | 45° | by how much a curved surface may turn along one edge (§11.3) |
| `Options::improvementRounds` | 4 | rounds in which tetrahedra get better shapes (§12.7) |
| `SizeField::maxGrowth` | 1.3 | how much longer than its neighbours an edge may be, about (§3.3) |
| `touching` | 1e-7, at most 1e-6 of the smallest `h` at a vertex, at least `err` | vertices and edges that are closer touch each other in a CAD model (§3.1). 1e-7 is `Precision::Confusion()` |
| `err` | 2e-15 · largest number in the formulas of the curves, at most 1e-7 | how wrong the points of CAD edges may be |
| `tol` | 1D mesh: min(1e-12 · largest coordinate, 1e-3 · smallest `h` on the boundary). CAD faces: max(min(max(1e-12 · largest coordinate, 10 · `err`), 1e-3 · shortest segment), `err`) | what is closer counts as one place in the 1D mesh, where that only has to cover rounding errors (§3.2, §5) |

The numbers have limits, too. No coordinate and no `h` may be larger than 1e30, neither `h` nor the domain smaller than 1e-30, and `h` must not be so small that the coordinates are too coarse for it (§4). Within that, all products in the predicates stay far away from overflow and underflow.

## 3. Sample the boundary

### 3.1 Points on the edges

§3.1, §3.2 and §11.7 are the only OCC code.

```
collect(faces, h):
    edges, verts = TopExp::MapShapes of all faces   // 1-based; orientation is ignored
    look at every face from the side that the normal of the first one points to
    for each edge e that a face f uses, unless it is degenerated or EXTERNAL:
        FORWARD:   left[e] = f                      // WrongLoops if another face is there: they overlap
        REVERSED:  right[e] = f                     // the same
        INTERNAL:  left[e] = right[e] = f           // unless e is on the boundary of a face
    side[e] = 1 if only left[e] is a face, −1 if only right[e] is one, 0 if both are
    add the corners inside each edge to verts and to the vertices of that edge
    connect()

connect():                                          // "close": closer than touching, in the plane
    make one vertex out of those that are close to each other
    for each edge e and each vertex v close to it: add v to the vertices of e
    for each two parts of edges between the same two vertices:
        if the middle of one is close to the other and no face lies between them: throw Crossing

sample(D, h):
    point i − 1 = position of verts(i)
    for each edge e:
        L = length of e;  longest = L/3 if e is closed, else L
        for each part of e between two of its vertices:
            N = ∫ ds / min(h, longest) along the part           // its length in units of h
            n = max(1, ceil(N − 1e-6))
            add n segments with equal shares of N, with this edge, side[e], left[e] and right[e]
```

- **The integral.** If `h` is a constant, the segments have equal arc lengths. For a function, the integral takes steps of `h`/4, and `h` counts as linear in each of them. `splitLongSegments` cuts the segments of a 1D mesh in the same way. It starts from the same end in whichever direction a segment runs, so a side that two regions use in opposite directions gets the same points twice.
- **Another look.** Such a step can meet a small spot that §3.3 has missed. Then `h` is more than twice as large at one end of it as the size at the other end allows. That place becomes a source (§3.3), the domain is looked at again, now with the new points on its boundary, and all edges are cut once more. This is done up to 10 times. Otherwise long and very short segments would be side by side.
- **Use `ceil`, not `round`.** The guarantees in §7.4 need every segment to be at most `h` long.
- **Closed edges** get at least three segments of similar length, so that they enclose something.
- **Corners inside an edge**, such as those of a polyline, are not cut off. A corner is where a curve turns by more than 20° at once and where the way over it is a detour of more than 0.003 `h`. So neither a polygon with many sides that stands for a circle nor a curve that trembles gets more points than `h` asks for.
- **Arc length** comes from a table of places on the curve (`src/ruler.hpp`). A step is halved until both of its halves are straight and the speed on them is even, so that a place is wrong by less than a thousandth of `h`. The places are not evenly spaced: waves could be in step with them, and then the curve would seem straight. Lines and circles need no table. `GCPnts_UniformAbscissa` gives the same points but can take a second for one long spline. How long a short piece is (§3.2) is measured on the curve itself.
- **Rounding errors.** The centre of a flat arc is far away, so the points of the arc are less exact than their own coordinates suggest. The same is true of a shape that a `TopLoc_Location` brings back from far away. `err` allows for that.
- **Edge order is irrelevant.** The result is an unordered set of segments, so `BRepTools_WireExplorer` is not needed.
- **Broken edges** are an error, `SamplingFailed`: one that is infinitely long, that does not go through its vertices, or that Open CASCADE cannot evaluate.
- **Versions.** The code compiles unchanged on OCCT 7.6.3 and 8.0.2. Each header has the name of its class.
- **`side` is 1 if the domain is on the left of `a → b`, and −1 if it is on the right.** So it is the winding number on the left minus the one on the right. Where it is 0 the domain is on both sides: between two faces, on slits (edges that a face uses in both directions) and on INTERNAL edges. Such segments stay in the mesh as constraints but do not separate inside from outside.
- **An edge between two faces is sampled once.** The triangles on both sides use the same segments, so the mesh conforms to the interface.
- **`left` and `right` are the numbers of the faces.** They take the place of `matLeft` and `matRight` until the mesh is finished, then the material ids of the faces replace them. So nothing goes unnoticed because two faces are made of the same material.

**Faces that touch must share the edge.** If each has its own, the two edges are sampled one by one, and the mesh can be torn between them: one chord on this side and two on the other leave a thin hole, although nothing crosses. `connect` finds such places. A stretch in which two edges run together ends where one of them ends, and that vertex is then a vertex of both. So the stretch is a part of both edges, between the same two vertices. (If a curve turns away where it has no vertex, their chords cross, and that is an error too.) `BRepAlgoAPI_BuilderAlgo` makes faces share their edges.

### 3.2 Chords that cross

A chord cuts off what lies between it and its curve. A point there would end up on the wrong side of the edge: outside the domain, or in another material. So the edge needs more points there.

![Chords that cross, and the same faces after halving](images/chords.svg)

```
keepApart(B):
    changed = all edges;  added = all points of B
    while changed is not empty:
        E = coarse(changed, added), except the segments that come from maxHalvings halvings
        add a point in the middle of each piece in E                        // half way along the curve
        changed = the edges of E;  added = the new points
    if coarse(all edges, all points, strict) is not empty: throw Crossing   // more halvings may help

coarse(changed, added):
    for each new segment s of a changed edge and each point x of B near s, and
    for each other segment s and each point x in added near s, unless x is at an end of s:
        C = the piece of the curve that s stands for
        if x is between s and C, or no more than tol/2 beyond C: take s
        if s takes more than 9/10 of the space between x and C: take s too, unless `strict`
    if two segments join the same two vertices: take both of them
    leave out the straight ones

x is between s and C if the loop out of C and s winds around it:
    | angle through which x sees a point move along C − angle through which it sees s | is 2π, not 0
```

- **In the picture** two arcs touch. Pieces of the outer one are halved, because points of the inner one are between its chords and the arc. More points on the inner arc would not help against that. The inner circle gets some because of the area, see below.
- **Only what is in the way is halved.** So a crescent gets many points in its tips, where it is thin, and few elsewhere. This has an end: where the crescent is thinner than `tol`, its two sides become one (§5.4).
- **The angle** is found by bisecting `C` as long as it is close enough to go around `x`.
- **Few points are near a segment.** `C` is inside an ellipse whose foci are the ends of `s`. A tree finds the points in a strip around `s` that is as wide as that, and another tree the segments in whose strips a new point is. Strips can run in any direction, so they hardly overlap even in a stack of thin layers. Boxes would.
- **Only what has changed is looked at again.** Points are only ever added, so a piece that is too coarse stays so until it is halved, and the order does not matter.
- **Straight edges** are never taken. If two of them cross, so do the faces, and that is an error.
- **Where edges cross**, no number of points helps. So all edges together get no more than 32 times the segments that they start with, or a million if that is more, and never more than ten million.

**Nothing else can go wrong.** If no point is between a chord and its curve, the chords divide the plane in the same way as the curves:

1. *Chords do not cross.* Let `p` and `q` be the chords of two pieces `P` and `Q`. The loops `P + p` and `Q + q` cross an even number of times, like any two loops. `P` and `Q` do not cross, since the faces are valid. If `p` and `q` crossed, they would do so once, so one of the numbers "`p` with `Q`" and "`P` with `q`" would be odd and the other even. Say that `P` crosses `q` an even number of times. Then `q` crosses the loop `P + p` an odd number of times, so one end of `q` is inside that loop: a point between a chord and its curve.
2. *Edges keep their order around a vertex*, by the same kind of argument.
3. *Every point stays in its region.* Replacing a piece by its chord changes the winding number of a loop around `x` by that of `P + p`, which is 0.

**Areas.** Such a mesh is valid, but a thin layer around a disk, for example, can become much larger in it. What a chord cuts off from the disk goes to the layer, and that can be more than the layer itself.

```
keepAreas(B):
    repeat:
        for each face: gain = Σ over its edges of the area between the chords and the curve,
                              which counts < 0 where the chords cut it off from the face
        level[e] = 0 for each edge e
        while a face has gain > ¼ of its area:
            level[e] += 1 for those of its edges e that add most per length,
                as far as maxHalvings and the number of segments allow
        halve the pieces of each edge e until every one comes from level[e] halvings at least
        halve what keepApart would halve because of the new points
    until nothing has changed
```

The area between a chord and its curve comes from inscribed triangles, by the rule of Archimedes for parabolas: the next ones add up to a quarter. Where they do not, or where the edge has few pieces, smaller triangles are looked at. Halving leaves about a quarter of that area, so the number of halvings is known in advance. A face that is less than 1e-7 wide on average is left alone, since that is nothing for Open CASCADE.

### 3.3 Sizes that grow too fast

Next to a jump of `h`, some triangles would have one short and two long sides. So the mesh uses the largest function that is nowhere above `h` and grows by at most `g = maxGrowth − 1` per unit of length:

    size(x) = min over all places y of the domain: h(y) + g·|x − y|

An edge of length `h` then has a neighbour of length `(1 + g)·h` at most, about.

![A jump of h, taken literally and with the limit](images/growth.svg)

Only those `y` matter from which `h` itself grows faster than that. They are the **sources**, the dots in the picture. Where there are none, `h` is used as it is.

```
limitSizes(h, domain):                              // src/sizes.cpp
    triangles = a few that fill the domain
    sources = []
    repeat, 10 times at most:
        found = look(triangles)
        if found is empty: break
        sources += found;  drop those that others make superfluous
    return size(x) = min(h(x), min over the sources y: h(y) + g·|x − y|)

look(triangles):
    for each triangle: its height on the longest side divides it into two halves;
        visit both as quadrilaterals, in which one side is only a point

visit(a, b, c, d):
    swap the pairs of opposite sides if ab and cd are the shorter pair
    if ab or cd is longer than the size at a corner, or than a tenth of the domain:
        halve both;  visit the two parts
    else for each side pq:
        if size(q) > size(p) + (g + 0.05)·|p − q|: p is a source      // a little faster will do
```

- **The triangles** are a CDT of the boundary alone (§5, §6), which takes hardly any time. In a CAD face each curved edge first gets 10 segments or more, because `h` may be small between a curve and a chord. If these cross each other, fewer have to do.
- **Quadrilaterals**, because most of these triangles are long and thin. Halving the longer sides leads to places about as far apart as the points of the mesh will be, in all directions. The look takes 2 to 6 calls of `h` per triangle of the mesh, and the front (§7) two more.
- **Several passes**, because a source makes the sizes around it smaller. So the next look takes smaller steps there and can find more, for example the rest of a thin line. Mostly the third pass finds nothing.
- **A tree of boxes** finds the sources that matter for `x`, starting with the smallest `h(y) + g·|x − y|`.
- **`interpolate`** makes a function that is linear in the triangles of another mesh. Those are the ones to look at then, and that takes no calls at all. Outside of that mesh, `size` is that of the nearest place in it.
- **Far too small `h`** must be an error, not a program that never ends. So the look also adds up how many triangles there will be, and more than 10⁹ are too many. At one million, and whenever the sum has doubled, it guesses the rest \[6, 7\]: It halves all quadrilaterals that are left, and their halves, and so on. But each time it keeps only about 300 of them, chosen at random, and one that had the chance `p` stands for `1/p` of them. The chance is proportional to the number of triangles that a part seems to have, as `h` at its corners tells, plus something for its area. In this way the guess follows thin lines, and spots that are spread over many thin parts.
- **No false alarms.** The average of all possible guesses is the sum that the look would come to. So if there will be 10⁸ triangles, at most one guess in ten can be above 10⁹. It takes five of them in a row to give up.
- **`h` is never called outside the domain**, where it may have no value. The one exception is the space between a curved CAD edge and its chords.

What can be missed is a spot that is smaller than the distance between those places, and a jump in the middle of a hole of the other mesh, if the new domain does not have that hole. If the front runs into something like that, see §7.3.

## 4. Project to 2D

```
toPlane(B, h):
    weld points that are closer than tol            // they get the position of the first one
    at each point require Σ side of starting segments = Σ side of ending ones   // else OpenBoundary
    c = mean of B.points;  s = one of them;  f = the one that is farthest from s
    require |f − s| ≥ 1e-30                             // else WrongLoops: all points are in one place
    M = the longest of the vectors (f − s) × (p − s)
    require |M| > 1e-12 · |f − s|²                      // else WrongLoops: all points are on a line
    A = ½ Σ_segments side · (a − s) × (b − s)           // 3D area vector: outer loop minus holes
    require A · wanted normal ≥ 0, if there is one      // else WrongLoops
    N = A / |A|                                         // the oriented face normal
    require |(p − c)·N| ≤ planeTolerance · min(h, |f − s|) for all points      // else NotPlanar
    e = coordinate axis with the smallest |component| in N
    U = normalise(e − (e·N) N)
    V = N × U
    O = (c·N) N                                         // the point of the plane closest to the origin
    P[i] = ((p_i − O)·U, (p_i − O)·V)
    return (O, U, V)
```

- **Loops that cancel each other**, as in a figure eight, have no `A`. Then `N` is `M / |M|`, on the wanted side or upwards. What is wrong with the loops shows in the plane, where the message can name their edges.
- **Coordinate planes are exact.** In a plane such as z = 5 the projection only drops a coordinate. In other planes it rounds by far less than `tol`.
- **`h` can be too small for the coordinates.** Numbers next to 1 are 1e-16 apart, so no point can be closer to another one. An `h` of less than 2e-15 of the largest coordinate in a coordinate plane is an error; how far that plane is from the origin does not matter. In other planes, and if `h` is a function, the limit is 1e-12.
- **Faces.** The wanted normal is that of the first face. The surfaces have to be planes too: if one is not a `Geom_Plane`, 9 × 9 of its points are checked. So a dome bounded by a flat circle is not in one plane, and §11 takes over.
- **`Interior::EvenOdd`.** For a 1D mesh whose segments have no direction, `N` comes from the points alone, and all sums of `side` only have to be even.

## 5. CDT of the boundary

### 5.1 Insert a point (used for boundary and interior points)

```
insert(X, seed, id = NONE):                         // X must be inside the circumcircle of seed
    cavity = [seed];  rim = []
    for t in cavity:                                // the list grows while it is traversed
        for i in 0..2:
            u = t.n[i]
            if t.s[i] = NONE and u ≠ NONE:          // never cross a segment
                if u in cavity: continue            // test with a per-triangle stamp
                if incircle(u, X) > 0: append u to cavity; continue
            a = t.v[i+1];  b = t.v[i+2]
            if orient(a, b, X) ≤ 0: return NONE     // a segment hides X; nothing changed
            append (a, b, u, s = t.s[i]) to rim

    x = id if given, else a new vertex at X
    delete the triangles of the cavity              // no segment between them: all have the same mat
    for (a, b, u, s) in rim:
        t = newTri(a, b, x);  t.mat = seed.mat
        t.n[2] = u;  t.s[2] = s
        if u ≠ NONE: u.n[sideOf(u, b, a)] = t
        from[a] = t                                 // small map: rim vertex → its new triangle
    for each new t:
        r = from[t.v[1]]
        t.n[0] = r;  r.n[1] = t
    return x
```

The `orient` test on the rim proves that the cavity is star-shaped around `X`. That is why §7 needs no point location.

### 5.2 Insert the boundary points

```
buildCDT(segments):
    c, D = centre of the bounding box of P, 20 × its larger side
    last = newTri(super vertices (c.x − D, c.y − D), (c.x + D, c.y − D), (c.x, c.y + D))
    for each boundary point k:                      // in the order described below
        t = locate(P[k], last)
        if a vertex m is closer than tol to P[k]: replace k by m in all segments; continue
        insert(P[k], t, k);  last = v2t[k]          // m would be a corner of t or on the rim of the cavity
    for each segment s with s.a ≠ s.b: recover(s)   // in random order
    if any crossing was noted: throw Crossing(all of them)

locate(X, t):                                       // only valid while there are no segments
    while some edge i of t has orient(t.v[i+1], t.v[i+2], X) < 0: t = t.n[i]
    return t
```

A finite super triangle is safe because the outer loop is enforced next and everything outside it is deleted.

**Tolerance.** `tol` covers rounding errors, for example where regions are computed one after the other: 0.3 is not 0.1 + 0.2, and a corner of one region is rarely exactly on a slanted side of another. Without it, such regions would be torn apart by cracks too thin to see. All decisions about the triangles themselves are still exact.

The other side of it: what is thinner than `tol` vanishes. Two lines that close to each other become one, see §5.4.

**Order.** Going along a smooth boundary point by point can take quadratic time. The points are inserted in random rounds of doubling size instead, each sorted along a Hilbert curve \[5\]. Points that share a cell of its grid are sorted along a finer curve of their own, so clusters of any size do no harm. Segments through a stack of thin layers can take quadratic time too if they come one after the other, so their order is random.

### 5.3 Recover the segments \[3\]

```
recover(s):
    a, b = s.a, s.b                                 // swapped if that takes a turn around fewer triangles
    if findEdge(a, b) = (t, i):
        for m in t.v[i], apex(t, i): if isOn(m): return split(m)
        s2 = t.s[i]
        if s2 = NONE: set s on both sides of the edge
        else if s2.edge = s.edge: merge s into s2   // in a 1D mesh: a slit, or a side of two regions
        else: note that s covers s2                 // §5.4
        return

    // go along a → b
    for each triangle t around a, p → q being its edge opposite a:
        for m in p, q: if isOn(m): return split(m)
        if orient(a, b, p) < 0 < orient(a, b, q): stop here and keep t, p, q
    right = [a, p];  left = [a, q];  crossed = [t]  // the vertices on either side, and the triangles
    loop:
        if edge (p, q) carries a segment s2: note the crossing (s2, s)
        step across (p, q) into the next triangle and append it to crossed;  r = its third vertex
        if r = b: append b to left and right;  break
        if isOn(r): return split(r)
        if orient(a, b, r) > 0: q = r, append r to left  else: p = r, append r to right
    if a crossing was noted: return                 // s is left out

    delete the triangles in crossed
    fill the space beside s with cdtOf(left) and cdtOf(right reversed), and set s between them

cdtOf(v₀ … vₙ):                                     // v₀ and vₙ are on s, the others all on its left
    take v₁ … vₙ₋₁ out of the chain in random order until one is left,
        but never one that is closer to s than both of its neighbours are at that time
    start with the triangle of that one, v₀ and vₙ
    for each of the others, x, the last one first:
        p, q = its neighbours when it was taken out // p–q is on the hull
        if orient(x, p, q) ≥ 0:
            add newTri(x, p, q);  lawson([edge p–q])
        else:                                       // x is inside
            insert(x, the triangle that is reached by going from p straight to x)
            recover the segments x–p and x–q
            take away the triangle (x, p, q)

isOn(m):
    orient(a, b, m) = 0 and m is ahead of a, or
    m is closer than tol to the line a–b, and closer to a and to b than they are to each other

split(m):                                           // vertex m lies on segment s
    s2 = a copy of s from m to b;  s.b = m
    recover(s);  recover(s2)

merge(s, s2):                                       // s, s2 join the same vertices; if in opposite
    s2.side += s.side                               // directions, turn s around first: −side, left ↔ right
    for each side: s2 takes the material of s if it names none; two different ones: throw WrongMaterials
```

- **Why `cdtOf` can trust `orient`.** The edges that `s` crossed lead from each `v` straight to `s`, in the same order and without crossing each other. So with any of the `v` left out, the space between the chain and `s` is still a flat sheet, though it may overlap itself. The rule about the neighbours makes sure that its angle at `x` is less than 360°. Then the sign of `orient` tells whether `x` sticks out or is inside. If `s` goes around the end of an edge, one vertex is in the chain twice, and the rule covers that as well.
- **`x` inside.** Then `x` cuts off the corner between `p` and `q`, and with it triangles in whose circumcircle it is not. Joining all vertices around them to `x`, which is enough in the first case, would not always give a Delaunay triangulation. So `x` goes in like any other point, and the two segments are recovered inside the sheet. That is the same task with fewer vertices.
- **Time.** Because of the random order, the time is about proportional to the number of edges that `s` crosses.

### 5.4 Layers that vanish

Two segments of different edges in one place can be a mistake: regions overlap there, or touch without a common edge. But it is all right if a layer between the two is only thinner than `tol` there, as in the tips of a crescent. Their materials tell.

```
joinLayers():
    for each place with more than one segment, all of them seen in the same direction:
        for each material m that one of them names on its left and another one on its right:
            there is a layer of m between those two, which has to go on somewhere (§6)
        if there is none beside one of them: note a crossing
        put one segment in their place:
            side = Σ side of all
            matLeft = the material that is named more often on the left than on the right
            matRight = the other way round
```

In CAD faces a segment without a material on one side has the outside there. So a gap between two faces is a layer too, and so is the inside of a drop, whose outline is a single edge. In a 1D mesh the name may just be missing, so without one it is a crossing.

### 5.5 Flips

```
flip(t, i):                                         // t = (a,b,c), u = t.n[i] = (d,c,b), shared edge b–c;
                                                    // no segment on it, so both have the same mat
    t becomes (a,b,d) with neighbours (old u across b–d,  u,                   old t across a–b)
    u becomes (a,d,c) with neighbours (old u across d–c,  old t across c–a,    t)
    move s[] in the same way
    repair the back pointers of the neighbours across b–d and c–a
    refresh v2t of a, b, c, d

lawson(stack of (t, i, p, q)):                      // edge i of t ran p → q when it was pushed
    while stack is not empty:
        (t, i, p, q) = pop
        skip if edge i of t is not p → q any more   // the flip that changed t has pushed p–q again
        skip if t.s[i] ≠ NONE or t.n[i] = NONE
        if incircle(t, apex(t, i)) > 0: flip(t, i);  push the four outer edges of the pair
```

## 6. Carve away the outside, spread the materials

```
carve():
    wind[t0] = 0 for one triangle t0 touching a super vertex
    flood over all triangles from t0; when crossing edge i from t into u:
        s = t.s[i]
        wind[u] = wind[t]                 if s = NONE
                  wind[t] − s.side        if edge i runs s.a → s.b
                  wind[t] + s.side        otherwise
        if wind[u] ∉ {0, 1}: throw WrongLoops(edge of s)

    for each region, that is all triangles that can be reached without crossing a segment:
        mat = the material that the segments around it name on this side, 0 if none does
        if two of them differ, or if the region is outside (wind = 0) and has one: throw WrongMaterials
        t.mat = mat for all its triangles

    for each place where a layer of a material vanished (§5.4):
        require a triangle of that material at one end of the segment,
            or at the end of a chain of such places                 // else throw Crossing

    delete the triangles with wind = 0;  set n = NONE where they touched a kept one;  refresh v2t
    for each segment that is left: matLeft, matRight = mat of the triangles on its two sides, or 0
```

A winding number other than 0 or 1 means that a loop runs the wrong way, or that a hole is outside the outer loop. A layer of which nothing is left is an error as well: then two regions cover each other, or one is too thin everywhere.

With `Interior::EvenOdd`, crossing a segment with odd `side` turns 0 into 1 and 1 into 0. Afterwards every segment gets the direction that it should have had.

**Interfaces** can be given in two ways, which can be mixed:

| | Segments between regions 1 and 2 | `side` |
| --- | --- | --- |
| Lines inside the domain | one, with `matLeft` and `matRight` | 0 |
| A loop around every region, with its material on the left | two in opposite directions with the same `edge`; §5.3 merges them | 1 − 1 = 0 |

Either way an interface is a segment with `side = 0`. No cavity and no flip crosses it, its points do not move, and it is an edge of one triangle on each side. So the mesh conforms to it as it does to the boundary, and from here on every new triangle takes over the material of the ones that it replaces.

## 7. Advance the front

### 7.1 States

```
classify(t):    R = |ab|·|bc|·|ca| / (2·|cross(b − a, c − a)|)
                t.r = R / h                             // h: the mean of the three corners
                t.state = DONE if t.r ≤ R_LIM·(1 + 1e-9) else OPEN
isFront(t, i):  t.state = OPEN and (t.s[i] ≠ NONE or t.n[i].state ≠ OPEN)
```

- **OPEN:** too large, still needs a point.
- **DONE:** small enough.
- **FROZEN:** too large, but no point can be placed, typically in a gap narrower than `h`. It counts as finished.

### 7.2 Ideal point for a front edge

```
idealPoint(t, i):
    A, B = P[t.v[i+1]], P[t.v[i+2]];   O = P[t.v[i]]
    l = |B − A|;   M = (A + B)/2
    n = (−(B − A).y, (B − A).x) / l                         // unit normal pointing into t
    q = ½·l · dot(A − O, B − O) / cross(A − O, B − O)       // signed distance M → circumcentre of t
    if q ≤ 0: return NONE                                   // O is already the natural apex
    H(h) = sqrt(max(h² − l²/4, h²/2))                       // apex height for two sides of length h
    h1 = mean of h at A and B
    G = M + min(H(h1), q)·n                                 // a first guess
    if a segment is between M and G: return NONE
    h2 = mean of h1 and h at G
    X = M + min(H(h2), q)·n
    if h2 > h1 and a segment is between M and X: return NONE
    if a segment is closer to X than CLEARANCE·h2: return NONE
    return X
```

The two sides end at the apex, so their `h` depends on where that is. One guess is enough. If `h` is a constant, the guess is the result.

The last test only matters where segments are longer than `h`, since others keep points farther away by themselves (§7.4). A point right beside a long segment would give a triangle without a height. To see whether a segment is in between, it is mostly enough to look at the next one or two triangles on the way from `M`. After 50 of them, and for the last test, a tree of all segments (§3.2) tells. In the last test only long segments matter: `X` sees no vertex closer than `d = R − q + min(H, q)` (§7.4), so a segment can only come closer than `c = CLEARANCE·h2` if it is longer than `2·sqrt(d² − c²)`.

The cap at `q` replaces the classic "connect to a nearby front node" rule. Close to an opposing front the circumcentre is close too, so the step shortens, or the triangle is already DONE.

### 7.3 Main loop

```
refine():
    classify every triangle
    Q = max-heap keyed on t.r;  push every OPEN triangle that has a front edge
    while Q is not empty:
        t = Q.pop()
        if t's slot holds another triangle now or t.state ≠ OPEN or t has no front edge: continue
        x = NONE
        for each front edge i of t, shortest first:
            X = idealPoint(t, i)
            if X ≠ NONE: x = insert(X, t)
            if x ≠ NONE: break
        if x = NONE:
            t.state = FROZEN;  wake(t);  continue
        classify every triangle created by insert
        for each created u:
            if u is OPEN and has a front edge: Q.push(u)
            if u is DONE: wake(u)

wake(t):                                            // the front has reached t's neighbours
    for i in 0..2: if t.s[i] = NONE and t.n[i].state = OPEN: Q.push(t.n[i])
```

Duplicate queue entries are harmless. An entry whose `r` is not that of the triangle in the slot is out of date. Taking the largest circumradius first matters: see §10. Largest means in units of `h`.

**Surprises.** If `h` is a function, the front stops when it has made twice as many triangles as expected (§3.3) and 10,000 more. Then `h` is far smaller in some place than anybody knew. Another look, now at the triangles that the front has made, finds the rest of that place, and everything after §3 starts again with the new sizes. Each time at least twice as many triangles are expected, so this comes to an end.

### 7.4 Why it works

With exact predicates, every segment at most `h` long, and lengths in units of `h`:

1. **Spacing.** A new point is at least `R_LIM` from every vertex it can see. Those vertices lie outside the circumcircle of `t`, and `X` is `q − min(H, q)` from its centre, so the distance is at least `min(R, H) ≥ R_LIM`.
2. **No encroachment.** For a segment of length `l ≤ 1` with midpoint `M`, spacing gives `|XM|² ≥ R_LIM² − l²/4 ≥ l²/4`. New points therefore never enter the diametral circle of a segment. This is the reason for `R_LIM = √½`.
3. **Termination.** Minimum spacing bounds the number of insertions, and only finitely many triangles can freeze between two insertions.
4. **Angles before smoothing.** The smallest angle of a DONE triangle is at least `asin(l_min/√2)`, `l_min` being its shortest edge. That is 30° for `l_min ≥ 0.707`, and 20.7° for `l_min = 0.5`.

Worse angles come only from segments shorter than `h/2` (short CAD edges, halved edges), sharp corners, and gaps narrower than `h`.

Longer segments are allowed, but then only the validity of the mesh is guaranteed, and that new points stay `CLEARANCE·h` away from them. `splitLongSegments` cuts them.

If `h` is a function, termination follows in the same way from its smallest value. The other statements hold approximately, because sizes a distance of `h` apart differ by no more than a factor of about `maxGrowth`.

## 8. Optimise

```
optimise():
    give all triangles and new vertices numbers in the order of a breadth-first search
    repeat smoothingSweeps times:
        for each vertex v created by refine():      // boundary vertices never move
            c  = mean position of the neighbours of v
            q0 = min quality over the triangles around v
            for step in (1, ½, ¼):
                Y = P[v] + step·(c − P[v])
                if min quality around v with v at Y > max(q0, 1e-10): P[v] = Y; break
        lawson(all edges)

quality(a,b,c) = 2√3 · cross(b − a, c − a) / (|ab|² + |bc|² + |ca|²)    // 1 = equilateral, ≤ 0 = inverted
```

The new numbers put neighbours next to each other in memory. That alone makes the smoothing three times as fast.

A move is accepted only if the worst triangle improves, so nothing inverts. The limit is 1e-10 and not 0 because the quality is rounded. The final `lawson` leaves a CDT. The loop ends early when no vertex has moved by more than a hundredth of the way to a neighbour. That takes 10 or 20 sweeps, and it is never more than 100.

## 9. Output

```
lift(O, U, V):
    boundary vertex: its original 3D sample, not the projected copy
    interior vertex: O + x·U + y·V
    triangles: v[0..2] of every triangle, with unused vertices dropped and ids compacted
    matID:     mat of every triangle
    segments:  every segment that is an edge of a triangle, with the materials on both sides
    source:    for every vertex its index in the 1D mesh, or −1
    h:         for every vertex its size (§3.3)
```

## 10. Tests

**Invariants**, checked by the unit tests in `tests/`

- Every triangle has `orient > 0`, and `n` and `s` agree on both sides of every edge.
- Triangle areas sum to `|A|`.
- Every segment is present, and every hull edge carries a segment, as does every edge between two materials.
- The area of each material is that of its regions.
- `apex(t, i)` is not inside the circumcircle of `t` for any edge without a segment.
- `V − E + T = 1 − (number of holes)`.
- Edges are about as long as `h` says, and `h` does not grow too fast from one end of an edge to the other.
- Before §8: no OPEN triangle is left, and every edge with an interior vertex is at least `R_LIM·h` long.
- On a curved surface: every point is on it, every triangle faces the right side, and every edge has one triangle on each side, except on the boundary. So the mesh of a closed surface has no hole. `V − E + T` is that of the surface, and the area, and the volume inside, come close to the exact ones.
- In a solid: every tetrahedron has `orient > 0`, and every face has one tetrahedron on each side, except on the surface. Every triangle of the surface is a face and tells the right materials, its points have not moved, and there is one wherever the material changes. The volume of each material is that inside its surface.

**Shapes**

| Shape | What it exercises |
| --- | --- |
| Square with side `k·h` | cocircular and collinear points |
| Disk, closed spline | curved and closed edges |
| 1° and 10° wedges | sharp corners |
| Two circles almost touching | gaps far narrower than `h` |
| Strip of height `h/10`, vertices staggered by `h/2` | FROZEN triangles |
| Lens of two arcs, `h` larger than the chord | two edges between the same vertices (§3.2) |
| Small hole between a coarse arc and its chord, or under a wave | a point between a chord and its curve (§3.2) |
| Circles and arcs that touch | the same in a cusp, with a thin domain and with a thin hole |
| Hole tied to the outline by a slit edge, INTERNAL edges and vertices | segments with `side = 0` |
| Polylines that are one edge | corners inside an edge (§3.1) |
| Layers, overlapping disks, coatings of 1/1000 of the radius, a shaft that touches its bearing | interfaces, points where three materials meet (§6) |
| Regions that differ by rounding errors, or have different points on a common side | `tol` (§5) |
| Faces that touch without a common edge | Crossing (§3.1) |
| REVERSED face, face with a `TopLoc_Location` | normal direction, placement |
| Open wire | error in §4 |
| Points in a flat strip, with several segments among them | points that cut corners off (§5.3) |
| Long segments beside fine ones | `CLEARANCE` (§7.2) |
| Rings, waves and crescents that are 1/100 000 as thick as long | areas (§3.2) |
| Crescents, lenses, drops and waves, and gaps of these shapes, that end thinner than `tol` | layers that vanish (§5.4, §6) |
| Flat arcs, small parts of large curves, shapes moved from far away | `err` (§3.1) |
| Spirals, stars, stacks of layers, one very fine spot | quadratic time (§3.2, §5.2, §5.3, §7.2) |
| `h` that grows from a point, a line, a circle, or in waves | edges as long as wanted (§3.1, §7.2) |
| `h` that jumps, with spots and wavy lines anywhere | sources (§3.3) |
| Spots, lines and triangles of another mesh in which `h` is far too small | the guess (§3.3) |
| Spots on an edge | another look (§3.1) |
| Loops of refinement, one fine point in a coarse mesh, another domain than before | `interpolate` (§3.3) |
| Spheres, tori, knots, Möbius strips and Klein bottles, stretched and twisted in the (u, v) plane | metric, seams, poles (§11) |
| Cones and other tips, spheres cut into slices | tips (§11.4) |
| Corrugated iron and other waves, steep ones and small ones, small dents | uneven places (§11.3) |
| Springs, threads and rings that are much narrower than `h` | points opposite to each other (§11.4) |
| Surfaces that jump, fold back, are pinched, or have noise or wrong derivatives | errors (§11.1, §11.6) |
| Solids after Boolean operations, fillets, lofts and pipes, sewn faces, shapes from a file | CAD faces (§11.7) |
| Flat triangles, copies of points and triangles, fans of 20,000 needles | the surface of a solid (§12.1) |
| Points on a grid, on a sphere, in one plane | ties (§12.2) |
| Twisted prisms, groups of random tetrahedra, flat solids, walls that end inside | edges and triangles that are missing (§12.3) |
| Blocks with notches that nearly meet, plates that are coarse above and fine below, thin bent plates | helpers in narrow places (§12.3) |
| Planes full of needles, also those of two long bars side by side: exact ones, turned ones, and with only a few digits | flips, rough planes (§12.3) |
| The same without swaps, without helpers, and if points find no place | exact points (§12.3) |
| Cavities, solids in each other and beside each other, walls outside, contradictions | regions and materials (§12.4) |
| Coarse surfaces with a small `h` inside, spots with a small `h`, loops of refinement | sizes in a solid (§12.5) |
| Layers of 1/1000 of the width | shapes that cannot get better (§12.7) |
| Points that nearly touch the surface, short edges on it | places for new points (§12.7) |

**Limits.** `robustness_test.cpp`, `occt_robustness_test.cpp`, `surface_robustness_test.cpp` and `tetrahedralize_test.cpp` have a test for each problem that was found by going to the limits: the largest and smallest numbers, an `h` that is far too small, curves that Open CASCADE cannot evaluate, and shapes that took quadratic time. `environment_test.cpp` has the same few meshes made with other rounding modes, floating-point traps, little memory, a small stack and several threads, and stops them at any of the places where they look whether to stop. `fast_math` builds the library within a project that is compiled with `-ffast-math`.

**Random input.** `random_test.cpp` and `occt_random_test.cpp` make up plane domains: loops on a grid, segments anywhere, regions of any shape, thin layers, plates with holes, overlapping faces cut by `BRepAlgoAPI_BuilderAlgo`, and shapes of any size, at any distance from the origin, with any `h`. `surface_random_test.cpp` does the same with surfaces: known ones with any parameterization, quilts of patches, holes and lines on them, and functions that nobody has seen before. `occt_random_test.cpp` also cuts and joins solids. `tetrahedralize_random_test.cpp` fills solids: groups of random tetrahedra that share walls, thin layers, and bodies with good surfaces, of any size and anywhere, with any `h`, and with errors in their surfaces. Each result must be valid in the sense of the list above, or there must be a good reason for the error. The tests try the same few thousand cases every time. The environment variable `ADELAIDE_TEST_SECONDS` makes each of them go on for that long, and `ADELAIDE_TEST_CASE` is the number of the case to start with.

**Reference numbers** for a plate with two holes, `h` = 1/880 of its length (one core, Release build)

| Quantity | Value |
| --- | --- |
| Time for 1.05 M triangles | boundary 0.003 s, front 1.2 s, smoothing 0.5 s |
| Triangles per cavity | 5.6 on average |
| Edge length | mean 0.999 `h`, standard deviation 0.015 `h` |
| Mean quality | 0.9992 after the front, 0.9996 after smoothing |
| Worst quality | 0.72 after the front, 0.81 after smoothing |
| Interior vertices with 6 neighbours | 99.4 % (65 % with a FIFO queue, 96 % with the shortest front edge first) |

The same for a unit square and `h = 0.0052 + 0.005·sin(200x)·sin(170y)`, which is far steeper than `maxGrowth` allows

| Quantity | Value |
| --- | --- |
| Time | 3.6 times as long per triangle; a fifth of that is `splitLongSegments` |
| Edge length | mean 0.95 `h`, standard deviation 0.10 `h` |
| Mean quality | 0.972 |
| Smallest angle | 29° |

The same for a million triangles on curved surfaces (§11) with a constant `h`. The numbers in brackets are for a function that does not tell its derivatives.

| Quantity | Sphere | Torus, `R` = 3`r` | B-spline, u is 10 times as fast at one end |
| --- | --- | --- | --- |
| Time | 4.0 s (5.6 s) | 4.5 s (5.1 s) | 4.8 s |
| Evaluations per triangle | 2.6 (7.7) | 2.7 (8.0) | |
| Edge length, mean | 0.991 `h` | 0.991 `h` | 0.989 `h` |
| Edge length, standard deviation | 0.043 `h` | 0.050 `h` | 0.052 `h` |
| Mean quality | 0.997 | 0.996 | 0.995 |
| Smallest angle | 36° | 37° | 38° |
| Interior vertices with 6 neighbours | 95 % | 93 % | 93 % |

With 1,400 triangles, so that `h` is 0.15 times the radius of the sphere, the standard deviation is 0.09 `h`, and the smallest angle is still 36°.

The same for a cube (§12) with `h` = 1/50 of its side, which has 35,172 triangles on the surface

| Quantity | Value |
| --- | --- |
| Time for 1.08 M tetrahedra | checks of the surface 0.1 s, first mesh with all its triangles 0.1 s, front 1.7 s, better shapes 7.1 s, the rest 0.6 s |
| Memory | 190 bytes per tetrahedron |
| Edge length | mean 1.04 `h`, standard deviation 0.14 `h` |
| Angles between two faces | 35° to 126° |

More rounds of §12.7 cost time and make most shapes a little better, but not the worst one. For `h` = 0.03 of the side, with 1 being the fullness (volume divided by the cube of the root mean square of the edges) of a regular tetrahedron:

| `improvementRounds` | 0 | 1 | 2 | 4 | 8 |
| --- | --- | --- | --- | --- | --- |
| Time | 0.8 s | 1.7 s | 2.0 s | 2.8 s | 4.8 s |
| Smallest angle | 0° | 35° | 35° | 35° | 35° |
| Mean fullness | 0.798 | 0.839 | 0.857 | 0.865 | 0.867 |

## 11. Curved surfaces

A surface is a function `S(u, v)` that gives a point in space, and a domain in the (u, v) plane. It is what a `Patch` says, or the surface of a `TopoDS_Face`. The mesh is made in the (u, v) plane with the parts of §5 to §8, but lengths and angles are those in space.

![A mesh in the (u, v) plane and in space](images/uv.svg)

- **What makes the mesh valid stays exact.** In the (u, v) plane every triangle has `orient > 0`, always, and no triangle is on two sides of a segment. This does not depend on what the surface is like.
- **What makes it good is computed from the surface** in plain `double` numbers: where a new point goes, and which edge is the better one.
- **Nothing is projected.** Every point of the mesh is a place in the (u, v) plane, so it is on the surface from the start. To look for the place on a surface that is closest to some point in space would take many more evaluations, and it can lead to a wrong place.

A triangle can still cut across a bend that is too sharp for it. So the sizes are smaller where the surface bends (§11.3), and in the end the mesh is checked in space (§11.6).

```
triangulate(parts, h):                              // src/patchwork.cpp
    regions = a CDT of the boundary of each part                        // §11.1, §11.2
    size = limitSizes(h, survey(regions))                               // §3.3, §11.3
    repeat:
        cut all lines into pieces of this size                          // §11.4
        if h is smaller somewhere than it seemed: lower size; continue  // §3.1, "another look"
        for each region: refine(); optimise()                           // §11.5
        flaws = findFlaws()                                             // §11.6
        if there are none: return join(regions)
        lower size at the flaws
```

### 11.1 The flat mesh

- **Scale.** The domain is multiplied by a power of two in each direction, so that the derivatives `Su` and `Sv` are about 1 long on average. A step in this flat mesh is then roughly as long as on the surface.
- **Start.** The scale comes from a CDT of the boundary as it is given (§5), and then the scaled points get another one. Flips could turn the first one into it, but for a tube that is much longer than wide there are very many of them: their number grows with the square of its length.
- **Metric.** A small step (x, y) in the flat mesh is `sqrt(E·x² + 2F·xy + G·y²)` long in space, with `E = Su·Su`, `F = Su·Sv`, `G = Sv·Sv`. A vertex has these numbers, its place in space, the derivatives, the unit normal and `h`.
- **Derivatives** that `S` does not tell, or not there, come from two more evaluations, a millionth of the domain away. If the places are not exact, for example because they went through `float`, the step is longer: up to a hundredth of the domain. In a very narrow strip it can be all of the width, because there the rounding errors alone are more than a millionth of it. The step goes to the side with more room, so `S` is never called outside the domain.
- **Checks.** 200 places, spread evenly over the domain, show whether `S` is finite, whether its derivatives go with its places, and how exact these are. An error of more than `h`/100 is too much.

### 11.2 Poles, seams and patches

Points of the boundary can be in the same place in space: at a pole, on both sides of a seam, or where patches meet. Then they are several vertices in the flat meshes but one point in the result.

```
joinSides():                                        // src/surface.cpp
    tolerance = a distance of at most 1e-6 of the size of the surface and 1e-3 of the smallest h
    for all points that are closer than tolerance: they are in one place
    for each segment: it is at a pole if both ends, and three places between them, are in one place
    for each place in the middle of a segment: divide the segment there
    for each two stretches of segments between the same two places:
        if they are equally long, and four places on one are also on the other: they are one line
```

- **The tolerance** has to tell apart what is one place and what are two. So it is chosen as far as possible from every distance between two points, whether that is a rounding error or the width of a thin layer.
- **A line is cut once** (§11.4). All of its sides get points at the same share of their length, so the triangles there fit together, whatever the parameterizations are like. A line can have more than two sides.
- **Triangles at a pole** that have a side there are only lines in space, the grey ones in the picture. The flat mesh needs them, the result does not have them, and the front takes them for finished.
- **Creases.** A line that divides a patch makes two parts out of it, each with a flat mesh of its own. So the surface can have a crease there, and its parameterization, too.
- **Thin parts** whose sides are one line vanish, like the layers in §5.4, and what is beside them is joined.

### 11.3 Bends

If the surface has the curvature `κ`, it turns by `κ·l` along an edge of the length `l`. That is to be `maxTurn` at most, so edges may be `maxTurn/κ` long there.

```
survey(region):                                     // src/survey.cpp
    for each triangle of the flat mesh: visit it as a quadrilateral, as in §3.3

visit(piece):                                       // knows 3 × 3 places on it
    if the surface turns by more than 0.4 from one of them to another: halve it; visit both parts
    κ = the greatest curvature in its four quarters, as the normals at their corners tell
    if maxTurn/κ < h:
        if κ is less than half as much in one of them, and the piece is longer than maxTurn/κ:
            halve it, too
        else: it is a bend

size(x) = min(h(x), min over the bends b: maxTurn/κ(b) + g·(distance from x to b))      // g: §3.3
```

- **Waves.** If the nine places were evenly spaced, the waves of corrugated iron could be in step with them, and it would seem flat. So the places in the middle are a bit off, each time by a different amount. Also, the chord between two places must be at right angles to the normals there. That shows a wave even if the normals are all the same.
- **Sharp edges.** Bends with a radius of less than `h`/10 are left out, as if they were creases: the triangles cut them off. Small fillets would otherwise get many tiny triangles that nobody has asked for.
- **Other uses.** The pieces follow the surface, so they are also the triangles in which §3.3 looks for sources and counts the triangles that there will be. A tree of boxes finds the bends that matter for `x`.

### 11.4 Lines

Lines are cut as in §3.1 (`src/lines.cpp`). But their pieces become straight, and nothing in space keeps a triangle from cutting through another one. So there is more to look at:

- **Chords** have to be more than 0.8 times as long as their pieces, so a circle gets three of them at least. Waves that stay closer to the chord than 1/20 of its length may be left out.
- **Lines beside each other**, for example the two rims of a ring that is much narrower than `h`: where they are closer than 1.5 times the height of a piece over its chord, each gets points opposite to those on the other one. So the triangles between them follow both.
- **Tips.** Close to the tip of a slender cone there is so little space around it that no good triangles fit in. So the first point on a line from there is where a ring around the tip is three edges long. The triangles of the start mesh tell how long the rings are. Beyond these, the length goes on with the same power of the distance: with the first one for a cone, with the second one for a cusp.

### 11.5 The front

`refine` works as in §7.3 (`src/sheet.cpp`). The radius `t.r` is the larger one of two: that of the triangle in the flat mesh, measured with the mean metric of its corners, and that of the triangle in space. The new point has to be right in space:

```
idealPoint(t, i):
    A, B = the ends of the front edge in space;  l = |B − A|;  N = the normal there
    q = the distance from the edge to the circumcentre, as in §7.2
    W = (A + B)/2 + min(H(h), q) · (N × (B − A)) / l            // in the tangent plane
    r = |W − A|                                                 // how long the new sides are to be
    d = the step in the flat mesh that leads to W, as the derivatives at the edge tell
    for part in (1, ½, ¼, ⅛):
        x = the middle of the edge + part·d
        repeat 6 times at most:
            p = S(x), with its derivatives
            if |p − A|² and |p − B|² differ from r² by less than 0.002·h², and p is in front of
                the edge: return x
            x += the step after which both would be r² if S were linear, but no longer than 0.4·h
    return the middle of the edge + d                           // it has to do

insert(X, seed):                                                // as in §5.1, but:
    incircle(u, X) is computed with the metric at X
    if a vertex of the rim is closer to X than 0.6·h, or a segment than h/3: return NONE
    flip the new edges as long as that lowers Σ 1/quality of the two triangles
```

- **Newton's method** takes one evaluation of `S` per step. Mostly one or two steps are enough, because the guess is good already, and none in a plane. This is all that takes the place of a projection.
- **Circumcircles** depend on where one measures, since the metric is different at each place. So there is no Delaunay triangulation in the strict sense. The cavity is star-shaped all the same, because `orient` decides about that, and flips repair what is left. They come to an end, because the sum gets smaller each time.
- **No edge twice.** In space, an edge from one side of a seam to the other can have the same ends as one that goes the other way around, for example in the last ring around a tip. That would be one edge for the result. So there is no flip to an edge if other vertices in the same two places have one.
- **No front.** The whole boundary of the domain can be at poles, for example if the centre of a sphere in polar coordinates is one pole and the outer circle the other one. Then a point far away from both is the start.
- **Smoothing** (§8) moves a point along the tangent plane towards the mean of its neighbours, and `S` tells where it is then. So it stays on the surface. Quality is measured in space, and is negative if a triangle faces the wrong side.

### 11.6 Flaws

If the triangles are too large for the bends, some can be turned over, or two can lie on each other. The flat mesh does not show this. So each mesh is checked in space:

- no triangle faces the other side than the normals at its corners,
- no two triangles have the same corners, or use an edge in the same direction,
- no new point is left without triangles.

At a flaw, `size` becomes half of what it was, and everything from §11.4 on is done again. If a region has flaws a second time, the sharp edges in it (§11.3) are looked at, too. After six times, or if this would take more than 100 times the triangles or ten million more, the error is `TooCoarse`.

If a surface folds back on itself, smaller triangles do not help. At a fold `Su × Sv` is 0, and beside it the normals point to opposite sides. Newton's method finds that place, and `SamplingFailed` names it. The same goes for a pinch.

At last, `join` puts the points on the lines first, each of them once, and leaves out the triangles that are only lines. Where two sides are joined, one segment with `side = 0` stands for both.

### 11.7 CAD faces

Each face is a part, and its edges are the lines (`src/shell.cpp`). An edge is cut on its curve in space, once for all faces. So faces that share it have the same points there.

- **From an edge to the (u, v) plane.** Each edge has a curve there for every face (`BRep_Tool::CurveOnSurface`), mostly with the same parameter as the one in space. If the parameters do not go together, both curves are measured, and a point is at the same share of both lengths.
- **Curves that are apart.** After a conversion, an edge can be farther from its curve in the (u, v) plane than anybody would like. Then its points in that plane are corrected by a few Newton steps, towards the place of the surface that is closest to the point in space. This is the only projection there is. It starts right beside the result, and other edges do without it.
- **Seams and poles** are part of the CAD model: an edge that a face uses twice, and degenerated edges. If a program has left one out at a pole, the loop has a gap above a single vertex, and it is closed there.
- **Chords in the (u, v) plane** can cross where a face is thin, or if a hole lies between a curve and its chord. Then the pieces are halved as in §3.2.
- **Splines.** The survey starts with at least two pieces between two knots.
- **Common edges.** As in §3.1, faces that touch must share the edge. Two edges in the same place are an error, `Crossing`, unless a face between them is so narrow.
- **Loose edges.** For Open CASCADE, an edge or a vertex may be as far from its face as its tolerance says. If the edges of plane faces leave the plane, the faces are filled like curved ones. But they are still seen from the same side, as in §3.1.

### 11.8 Limits

- A crease without a line is cut off by the triangles, or gives `TooCoarse`. In CAD faces, `ShapeUpgrade_ShapeDivideContinuity` makes edges of them. A pole has to be a side of a part or a line across it, not a single point in the middle.
- Only the points of the mesh are on the surface. If two walls are closer to each other than about `h²/8R`, where `R` is their radius, their triangles can cross.
- Coordinates can be up to 1e12 times as large as `h`, as in §4.
- A surface with thousands of waves that are much smaller than `h` ends in an error or in very many triangles, and it can take half a minute to tell.

## 12. Solids

The input is a surface mesh: triangles that enclose a solid, and maybe others inside that divide it into materials. The output is tetrahedra. Every triangle of the surface is a face of them, just as it was given. No point of the surface moves, and no point is added to it. So two solids that have the same triangles on a common side fit together.

The idea is that of §1 \[8, 9\]. A valid mesh covers the solid at every step, and the front only decides where the next point goes.

![The front in a solid](images/layers.svg)

- **What makes the mesh valid is exact.** The mesh fills a large box around the solid without gaps, and every tetrahedron has `orient > 0`, always. No decision about that has a tolerance.
- **What makes it good is computed** with plain `double` numbers: where a point goes, and which connections are the better ones. An error there costs some quality, but the mesh stays valid.
- **The surface is all there is.** Whether it comes from CAD faces, from patches or from a file makes no difference, and none of this is OCC code.

```
tetrahedralize(S, h):                               // src/tetrahedralize.cpp
    tidy(S);  check(S)                              // §12.1, src/skin.cpp, src/crossings.cpp
    for seed in 0, 1, …, 19:                        // other random numbers each time
        M = delaunay(points of S)                   // §12.2, src/tets.cpp
        recover(S)                                  // §12.3, src/recover.cpp
        findRegions()                               // §12.4, src/regions.cpp
        size = limitSizes(h, M)                     // §12.5, src/sizes.cpp
        repeat:
            advance();  fillLarge()                 // §12.6, src/front3.cpp
            if h was nowhere smaller than it had seemed: leave this loop
            lower size;  M = the mesh as it was before the front
        improve()                                   // §12.7, src/improve.cpp
        if audit(): return the tetrahedra inside    // §12.8
                                                    // if any step fails, the next seed is tried
    throw NoRoom
```

### 12.1 The surface

`tidy` never changes the shape.

- **Points in the same place** become one. The tolerance only has to cover rounding errors. It is 1e-12 times the largest coordinate, but at most a thousandth of the longest edge of any triangle.
- **Flat triangles**, those with all corners exactly in one line, are left out. The triangle beside the longest side is cut in two where the third corner is, so the surface stays closed.
- **Copies.** Triangles with the same corners become one, and their `side` are added. So solids can be given with their whole surfaces, one beside the other. The sides that they share turn into walls with `side = 0`.

`check` throws an error if this is not the surface of a solid.

- **Closed.** At every edge, the triangles that run along it in one direction must have the same sum of `side` as those in the other direction. Otherwise it is `OpenBoundary`. Triangles with `side = 0` do not count, so a wall can end anywhere inside.
- **No crossings.** Triangles may meet at the corners and edges that they share, and nowhere else. A tree of boxes finds those that are close to each other, and then the signs of `orient` decide.
- **Speed.** The box around a long thin triangle can be almost empty and still touch many others. So such triangles are cut into as many as 32 parts for this. If more than 50 triangles share a corner, all of their boxes touch there. So these are compared by their directions, as seen from the corner.

### 12.2 The mesh

```
vertex v         V[v] position;  what it is for: the surface, the box or the volume
tetrahedron t    v[0..3] corners, with orient(v[0], v[1], v[2], v[3]) > 0
                 n[0..3] what is behind the face opposite v[i]: a tetrahedron, which of its faces
                         that is, and whether the face is locked
                 region  the number of its region (§12.4)

orient(a,b,c,d)  > 0 if a, b, c are counter-clockwise, seen from d
insphere(t,x)    > 0 if x is strictly inside the sphere through the corners of t
```

- **Locked faces** are the triangles of the surface. No change removes one, and no cavity goes through one.
- **Two ways to change it.** `replace` exchanges some tetrahedra for others. Before that it checks that the new ones are positive, that they have the same faces on the outside, and that no locked face gets lost. If anything is wrong, it does nothing. `fill` joins a point to the faces around a cavity, after `orient` has told for each of them that the point sees it from inside. All other code can only choose between valid changes. So a mistake there cannot break the mesh.
- **Signs** are exact, as in §2. Some points are fractions with any number of digits (§12.3), and the signs are exact for these too. The numbers for that are in `src/exact.cpp`, so no other library is needed.
- **Ties.** If five points are on one sphere, the answer is as if each of them were lifted a tiny bit out of space, those with high numbers far more than the others \[10, 11\]. So there is always an answer, and answers never contradict each other. Regular grids need nothing special.

`delaunay` starts with five tetrahedra in a box that is four times as large as the solid. It adds the points as in §5.1: a walk leads to the tetrahedron with the point \[12\], the cavity is what has the point in its sphere, and the point is joined to the faces around it. The order is random, but in rounds that are each about eight times as large as all before, and along a Hilbert curve in each round \[5\]. So the walks are short.

The corners of the box count as infinitely far away, which turns a sphere through some of them into a half space. Otherwise some triangles on the outside of a flat solid would be missing, because the spheres there are larger than the box.

### 12.3 The surface becomes a part of the mesh

The Delaunay mesh has most triangles of a good surface as faces already. Others are missing, and sometimes they cannot be there at all: some solids cannot be divided into tetrahedra without another point. The smallest one is a twisted prism with six corners \[13\]. So points can be necessary, but only inside. They are called helpers.

`recover` brings in the edges first, short ones before long ones, and then the triangles. Each step only gets what the one before has left. The table shows how many edges that is:

| | 204 CAD parts with good triangles | 203 with the triangles that CAD programs draw them with, many of them needles | 157 STL files |
| --- | --- | --- | --- |
| In the mesh from the start | 2,937,673 | 858,037 | 632,416 |
| Swaps and flips | 58,859 | 115,825 | 76,014 |
| Helpers | 915 | 4,671 | 6,248 |
| Exact points | 39 | 2,380 | 2,256 |

- **Swaps.** The straight line between the two ends goes through some faces and edges of the mesh. Each of them can be removed: an edge by filling the ring of tetrahedra around it in another way \[14\], a face by making three tetrahedra out of the two beside it. A change is taken if the line crosses less after it. Twice it may cross as much as before. If a ring cannot be filled, swaps at its spokes make it smaller first. Triangles come after that in the same way: the edges that go through them are removed.
- **Flips** (`src/planes.cpp`). Many edges that are missing belong to a plane of the surface, and other edges in the same plane cross them. Then it is enough to change this plane, as in §5.5. Where the way from one end to the other has a corner beside it that sticks out, one flip after the other cuts this corner off, always the highest first, until nothing is left in the way. A flip exchanges two triangles in the plane and the tetrahedra at their common edge. If there is no other way to fill these, one helper goes above the two triangles and one below. The rest of the plane stays as it is. This is the first thing to try if four or more things are in the way, because then swaps take long and hardly ever succeed. After 16 flips that were not possible the edge has to wait, because then it has never worked.
- **Helpers.** If both are stuck, a point goes beside what is in the way: beside an edge, halfway to one of its ends and a little out of the plane that it has in common with the line, or into a face. Then swaps go on. After eight points that have not helped, the edge has to wait for the next step, and also if more than 25 things are in the way, because then this hardly ever works.
- **Exact points.** What is still left is done in a way that always leads to the goal \[15, 16\] (`src/exactpoints.cpp`). First the edge comes in pieces: with a point in its middle, one in the middle of each half and so on, as long as a piece is missing. These are at most ten more than there are things in the way. Where that does not go on, each face or edge in the way is divided by a new point, which is exactly on the edge. If all edges of a triangle are there, it is covered in the same way, with new points where edges of the mesh go through its plane. A point like that is a fraction, because hardly any `double` is exactly on a line. Then all these points have to leave the surface again, one after the other:

```
removeTemp(q):
    the triangles of the surface at q divide what is around q into parts
    in the plane of each of these triangles there is a polygon around q: divide it without q
    for each part:
        x = the corner of it that sees all of its faces from inside and makes the best shapes,
            or if there is none, a new helper: a short step from q into this part
        join x to the faces
```

- **Why that works.** `q` sees all of the part, except that the polygons are in its own plane. So if the step is short enough, a place beside `q` sees all of it, including the polygons. With fractions no step is too short.
- **One edge at a time**, the one that crosses least first. Its points leave the surface before the next one comes. So there is never much in the way, and swaps are enough for many edges that were stuck before.
- **Whole planes** (`src/cover.cpp`). If five or more edges inside a plane of the surface are missing, all of it is covered at once: first come the edges around it, then any triangles inside, with points at random places if a lot goes through it. When these points are gone, flips turn the triangles into the right ones. With thousands of needles that is a lot easier than one edge after the other.
- **Walls that end inside.** A triangle that is alone at its edge does not divide what is around a point on that edge. So for a moment a second triangle is added there, on the other side.
- **Places for the helpers** (`src/snap.cpp`). At the end every point needs a position with `double` numbers. So each helper moves as far away from the faces around it as it can get, right after the step that has made it. Otherwise the next ones would be even closer to the surface. The best place is the solution of a linear program with four unknowns, and for so few there is a simple method \[18\] (`src/program.hpp`). If there is no room for that, the mesh around it changes: swaps remove flat tetrahedra, or all edges of the helper until it can vanish, or another helper takes its place farther away from the surface. After each step, helpers that are not needed any more vanish at once, namely when a neighbour sees all that is around them. One with thousands of faces around it is looked at again only after some of them have changed, and swaps are tried again only when there are a quarter more or less of them.
- **Very flat solids.** Two walls can meet at an angle of 1e-10 and less. Then nearly every direction from their edge leads out of the solid, and the sum of their normal vectors is nothing but rounding errors. So the step from `q` into a part is a mixture of directions within both walls, computed with fractions. The distance to a face counts compared to the width of the surroundings in the same direction, and random steps go towards a place in one of the tetrahedra around a point. So it hardly matters how flat a solid is.
- **Rough planes.** If a solid was turned, or comes from a file with a few digits, the points of its planes are a little off. Then the Delaunay mesh has flat tetrahedra there, and each of them holds both diagonals of a quadrilateral. A few of these do no harm. But the end of a cylinder may consist of thousands of needles, and nearly all of them are hidden behind flat tetrahedra. Swaps would need thousands of helpers to get through.

So before anything else, `findRoughPlanes` looks for parts of the surface whose points are all close to one plane, within a thousandth of their length. If 20 % of the edges in one of them are missing, and at least ten, the mesh is made again, with care: nothing flat may be left in these planes.

- **Two planes can look like one,** if there is a very small angle between them. So a part whose points are farther off than single precision explains is divided again, with less and less of an angle allowed between its triangles. It stays divided if a large piece of it is a lot closer to a plane than all of it.
- **Planes go on beside their triangles.** All points of the surface that are as close to a plane as its own belong to it. Otherwise flat tetrahedra between those would still be in the way. So the plane has to be right far away from its triangles, too. A linear program finds the one whose farthest point is as close as possible.
- **In a plane, circles decide.** If a new point is in the same plane as a triangle, it counts whether it is inside the circle through the corners of that, not whether it is inside the sphere of a tetrahedron. So the tetrahedra on both sides get the same answer.
- **Every face around the cavity must be well in sight** of the new point. If one is not, or if it is in the same rough plane, the tetrahedron behind it makes way, too.
- **Some points have to wait.** If there is no such cavity for a point, it waits until the others are there. If that does not help, all starts again in another random order, up to five times.

After that a rough plane is full of triangles, like an exact one, and flips do the rest. For these, `orient` tells how the points in the plane are arranged, as seen from a corner of the box. That is so high above them that a little roughness makes no difference. The mesh is as valid as ever, because all this only decides which tetrahedra make way for a point, and in which order.

- **Pins between the needles.** If other parts of the solid go through a plane, flips there soon come to an end. So if five or more edges are still missing in a rough plane, all of it is covered like an exact one: first with any triangles, and new points where something goes through it. If the mesh has no good place for a point there, one somewhere else in the same triangle will do. All of these have to be just as close to the plane as the others, not exactly in it. But they come from each other, so with nothing but doubles they would get rougher and rougher. They have 100 binary digits.
- **Some points are stuck.** Such a plane is not quite plane, so a point may find no way out of it. Then it waits until the others are gone. If that does not help either, it becomes a helper, and only the edges beside it are still missing. All this is tried up to three times. If it fails, everything that would be in the way later is taken back, and the edges come one by one.
- **Not everywhere.** A solid can be so flat that all of it looks like one rough plane. Then nothing but flat tetrahedra can fill it, and a lot more edges are missing in the mesh with care. So if there are 1.5 times as many, the first mesh is used after all. In other cases it is hard to tell which one is better. So if more than a tenth of the missing edges are left after all this, the first mesh gets its chance without care, and the one with fewer missing edges stays.

How long the exact points take is a matter of luck. With some random numbers a surface is done in 0.1 s, and with others the same one gets into a tangle and would take minutes. Nobody can see that coming, but it shows in the number of points. So if there are more than 100 for each edge and each triangle that swaps and helpers have left, everything starts again with other random numbers. The next limit is 1.5 times as high, because a few surfaces do need more.

### 12.4 Regions and materials

This works as in §6. A region is what can be reached without going through a locked face. The first one is around everything and has the winding number 0. Behind each triangle the number is larger by `side` than in front of it. It must be 0 or 1, otherwise it is `WrongLoops`.

A region has the material that the triangles around it name on this side, or 0 if none does. If two of them differ, or if one names a material outside, it is `WrongMaterials`. Walls outside are dropped.

What is outside stays in the mesh until the end. It gets no more points.

### 12.5 Sizes

On the surface the size is given: at each point it is the mean length of the edges there, and in the triangles it is linear between the corners. Going inside, it becomes `h`. A point without triangles has the size of its place.

```
size(x):
    s = min(h(x),  for all sources p:                size(p) + g·|x − p|)          // §3.3
    s = max(s,     for all places p on the surface:  size(p) − max(g, 4)·|x − p|)
    s = min(s,     for all points p of the surface:  size(p) + g·|x − p|)
```

- **Where `h` is smaller** than the triangles of the surface, the sizes fall quickly, but not at once. Small tetrahedra do not fit to a large triangle. With a slope of less than 4, a coarse surface would keep `h` from being small far into the solid. With more there are flat tetrahedra beside it. A thin plate with large triangles gets only a few large tetrahedra, however small `h` is. Where thousands of needles are side by side, a few of them stand for all.
- **Where `h` is larger**, the sizes grow with the slope `g`, as everywhere.
- **Sources** are places from which `h` grows too fast (§3.3). A first look divides the tetrahedra of the empty mesh across their longest edges, until these are not much longer than `h`. It takes about a thousand of the parts, chosen as in §3.3, and tells how many tetrahedra there will be. If there would be more than 250 million, the error is `InvalidInput`.
- **The front looks at all of `h`** on its way. So after each round, all edges of the mesh are checked, and the middle of each tetrahedron. If a size is more than 1.2 times as large as the one beside it allows, that is a source, and the front starts again from the empty mesh. It does so three times at most, if the number of tetrahedra stays as expected.
- **Another mesh** as `h` (`interpolate`) tells all of its sources at once, so mostly one round is enough.
- **Loops.** `mesh.h` becomes the `h` of the next mesh. The edges that `splitLongEdges` makes are a little shorter than `h`. With their lengths in `mesh.h`, the surface would get finer in each round, even if nobody asks for that. So `mesh.h` has `h` itself on the surface, too. Only where the mean length of the edges is less than 0.45 or more than 1.3 times `h`, it has that of the longest one. Then the next `splitLongEdges` leaves them alone.

### 12.6 The front

```
advance():
    a tetrahedron is finished if the radius of the sphere through its corners is ≤ 0.8·h
    repeat, layer by layer, until no tetrahedron is unfinished:
        for each unfinished t that this layer has not made:
            for each face (a, b, c) of t that is locked or has a finished one behind it:
                buildOn(a, b, c)
            if t is still there: it counts as finished from now on

buildOn(a, b, c):
    q = the centre of the circle through a, b and c, or if that is outside the triangle, a place
        between it and the middle of the triangle that is not farther away than a side
    x = the point above q with the distance h to a, b and c, corrected twice with the size at x
    t = the tetrahedron with x in it; the walk to it does not go through locked faces
    C = the cavity of x
    if a corner of C is closer to x than 0.7·h, or a locked face closer than 0.35·h: return
        // as soon as one is found: beside a fan of needles, C can have thousands of tetrahedra
    fill(x)

fillLarge():
    for each tetrahedron inside with an edge longer than 1.5·h, also the new ones:
        try the same with the centre of its sphere, or with the middle of the edge
```

- **The front is implicit**, as in §1. It is made of the faces between finished and unfinished tetrahedra, and there is nothing to be closed when fronts meet.
- **Above a triangle that is too large**, the point goes higher than `h`: its distance to the corners is at least 1.15 times that of `q`.
- **The end.** Every layer makes points, which keep their distance from all others, or finishes tetrahedra. So this comes to an end. It also stops if there are far more tetrahedra than expected. Then `h` is smaller somewhere than it had seemed.

### 12.7 Better shapes

In a plane, good places for the points give good triangles. In space four points can have good distances and still be almost in one plane, and a Delaunay mesh does not avoid that. After the front, about one tetrahedron in 200 has an angle of less than 10° between two faces. So this step matters more than in §8, and it takes most of the time. It is a simple form of what \[17\] does.

The quality of a tetrahedron is the smallest squared sine of the six angles between its faces. For blunt angles only half of it counts, so a flat one is worse than a needle. A regular one has 0.89. How much a bad one counts is its weight, about 1/√quality, which is 1 / sine of its smallest angle: two of them with 10° are as bad as one with 5°. The entries of a stiffness matrix grow like that, too.

```
improve():
    options.improvementRounds times:                // 4
        for each point inside: move it to the best of 10 places        // lowest sum of the weights
        for each tetrahedron with an angle below 44°: swap             // the same
        in the first 3 rounds: remove points that are closer than 0.6·h to another one
        for each tetrahedron with an angle below 35°, the worst first: repair it
    up to 8 times: the same, but only around the tetrahedra that are still below 35°
    up to 16 times: repair the worst ones, at any price            // only below 1° or twice the smallest angle
                    // until 30 of them are better, or 10 if the worst one is below 5°
    after each of these rounds: move the points around all that has changed, and swap there    // lowest sum

repair(t):                                          // until one of these helps
    move its corners, so that the worst tetrahedron around them gets better    // 60 places each
    swap, so that the worst one gets better         // edges and faces, as in §12.3
    remove one of its corners
    put a point into it or beside it                // not in the first round
```

- **Places.** The first four are the mean of the centres of the spheres around the point, weighted by volume, the mean of the middles of the faces around it, and halfway to both. The others are random steps, which get shorter if they do not help. For a tetrahedron that is as good as flat they can get very short, because all places where none is flat can be very close to each other. Four tetrahedra are measured at the same time, if the processor can do that.
- **Nothing gets worse.** A point only moves, and connections only change, if the worst tetrahedron that takes part is no worse than before, or if it is above 35° anyway. Only where two points are too close to each other, the shapes may get a little worse so that one of them can go.
- **All together.** A swap that only looks at the worst one often makes two bad ones out of a very bad one. So in the rounds over all of them, a swap must lower the sum. This makes the mean of the smallest angles 1° larger.
- **Hopeless ones.** Nothing helps a tetrahedron on a triangle of the surface that is a needle. Whatever is tried moves the points beside it closer to the surface, and all others there get flat for a gain of nearly nothing. So for the sake of the worst one, no point moves or gets added if all others around it that are below 35° lose more than it wins. And from 0.05° to 0.1° there is not much to win. For this the weight is 1/√(quality + sin² 1°) + 0.01/√quality. The first part cannot get larger than 57, and the second one only matters for those that are as good as flat. With 1/√quality alone, a step of 0.001·`h` in a CAD part, which is a strip of needles, made hundreds of tetrahedra beside it flat. Points with more than 100 tetrahedra around them wait for the last rounds, because they take long.
- **The last rounds.** A few very flat ones can cost a solver more time than many bad ones. So in the end the worst of all get better at any price. As long as one of them is below 5°, a round is over when ten of them have got better, because all others around them pay for it. Otherwise these are 30, because many solids have the same bad place many times. A round is also over after four times as many attempts. Nothing helps those at the sharp edge of a blade, so what has failed waits until something around it changes, and what is bad elsewhere gets its turn. After each round the shapes around all that has changed get better together, so the others get back a part of what they have paid. If there is one below 1°, and more than 160 have less than twice its angle, these rounds could not repair all of them. Then the surface has too many needles, and there are no last rounds.
- **Room for a point.** Where two triangles of the surface meet at nearly 180°, one flat tetrahedron is often alone behind their edge. No swap changes that, and a point inside it makes four flat ones. So the point goes a bit away from it, and all that is in the way of the point is removed: every tetrahedron that would only leave the point a face for a bad one. At first these need four times the quality of the flat one. If no place gives that, 1.2 times are enough. This is only done for nearly flat ones, and at any price for all.
- **Flat ones.** For a tetrahedron with an angle of 10⁻⁹°, one of 0.01° is a lot better, although its quality is still nearly 0. So what counts for such a one is not by how much it gets better, but how many times. Swaps need a factor of 2 in the quality, and new points one of 10.
- **Distances.** No point is put closer than 0.05·`h` to another one, and none moves so close. Beside a point of the input that nearly touches the surface, the next one would otherwise go into the narrow gap between them, then one into the gap beside that, and so on. There is one exception. Where long needles end at a rounded edge, `h` is large, but the triangles of the surface are tiny, and no place between them has this distance. So if a tetrahedron there has an angle below 0.06°, a new point can be as close as 0.3 times the shortest edge of these triangles. Without this rule, one in four bars with such edges kept tetrahedra with angles below 10⁻⁶°.
- **Needles on the surface.** The angles beside a needle depend on how close the next point is to its short edge. So if the shortest edge of a bad tetrahedron is on the surface and the search from its middle fails, a second one starts beside this edge. With the distances from above, the smallest angle is 0.7° to 4° beside an edge with a length of 0.001·`h`, 2° to 8° with 0.003·`h`, and 5° to 14° with 0.01·`h`.
- **What stays.** A tetrahedron between two triangles of the surface has their angle, whatever is done. If a solid is thin compared to its triangles, or if these are thin, many of them stay below 35°. If that is more than 1 in 20 and more than 1000, only those below 10° get new points, because more points would not help the others. And if a round then leaves nearly as many as the one before, it was the last.

### 12.8 The end

`audit` checks the mesh once more, with nothing but the points and the corners of the tetrahedra: no point of the surface has moved, every tetrahedron is positive, every face has two sides or belongs to the surface, and every triangle of the surface has the right materials beside it. If something is wrong, the next seed is tried, as if a step had failed.

This is rare. Of 95,000 random solids, some of them 10¹⁴ times as wide as high, 4 needed another seed, all because of the limit for exact points (§12.3). If 20 seeds fail, the error is `NoRoom`. That happens if a point is needed where there is no `double` number between two walls. A twisted prism between 1 and the next number is such a solid. If a single number is between its ends, that is enough.

The points of the surface come first in the result, in their old order. The new points and the tetrahedra follow each other along a Hilbert curve.

### 12.9 Finer surfaces

`splitLongEdges` prepares a surface that is coarse, such as a cube with 12 triangles (`src/refine.cpp`). All edges are cut as in §3.1, and then the front of §7 fills each triangle with others of the right size. If a triangle is so narrow that this does not fit to its sides, the points of its longest side are joined to those of the other two.

The new points are on the old triangles, so the shape does not change. Triangles with the same corners get the same points, also in another surface. So the sides that solids share still fit together.

### 12.10 Limits

- The tetrahedra can only be as good as the surface lets them. Its narrow triangles, sharp edges and thin places stay.
- If a surface has thousands of long and very narrow triangles that run past each other in different directions, hundreds of edges can need exact points (§12.3), and each of them hundreds of points. This can take many minutes.
- Where a point is needed between two walls, there has to be a `double` number for it. So they must not be closer to each other than about 1e-15 of their coordinates.
- A spot in which `h` is small can be missed if it is smaller than half of an edge around it. Then no place in it is ever looked at. If `h` is another mesh, this cannot happen.
- 250 million tetrahedra are the most. They would need about 50 GB of memory.

## References

1. S. Rebay, "Efficient unstructured mesh generation by means of Delaunay triangulation and Bowyer–Watson algorithm", *J. Comput. Phys.* 106(1), 125–138, 1993. doi:10.1006/jcph.1993.1097
2. D. J. Mavriplis, "An advancing front Delaunay triangulation algorithm designed for robustness", *J. Comput. Phys.* 117(1), 90–101, 1995. doi:10.1006/jcph.1995.1047
3. J. R. Shewchuk, B. C. Brown, "Fast segment insertion and incremental construction of constrained Delaunay triangulations", *Comput. Geom.* 48(8), 554–574, 2015. doi:10.1016/j.comgeo.2015.04.006
4. J. R. Shewchuk, "Adaptive precision floating-point arithmetic and fast robust geometric predicates", *Discrete Comput. Geom.* 18, 305–363, 1997. doi:10.1007/PL00009321
5. N. Amenta, S. Choi, G. Rote, "Incremental constructions con BRIO", *Proc. 19th Annual Symposium on Computational Geometry*, 211–219, 2003. doi:10.1145/777792.777824
6. D. E. Knuth, "Estimating the efficiency of backtrack programs", *Math. Comp.* 29(129), 122–136, 1975. doi:10.1090/S0025-5718-1975-0373371-6
7. P. C. Chen, "Heuristic sampling: a method for predicting the performance of tree searching programs", *SIAM J. Comput.* 21(2), 295–315, 1992. doi:10.1137/0221022
8. P. J. Frey, H. Borouchaki, P.-L. George, "3D Delaunay mesh generation coupled with an advancing-front approach", *Comput. Methods Appl. Mech. Engrg.* 157(1–2), 115–131, 1998. doi:10.1016/S0045-7825(97)00222-3
9. P.-L. George, H. Borouchaki, P. Laug, "An efficient algorithm for 3D adaptive meshing", *Advances in Engineering Software* 33(7–10), 377–387, 2002. doi:10.1016/S0965-9978(02)00065-0
10. H. Edelsbrunner, E. P. Mücke, "Simulation of simplicity: a technique to cope with degenerate cases in geometric algorithms", *ACM Trans. Graph.* 9(1), 66–104, 1990. doi:10.1145/77635.77639
11. O. Devillers, M. Teillaud, "Perturbations for Delaunay and weighted Delaunay 3D triangulations", *Comput. Geom.* 44(3), 160–168, 2011. doi:10.1016/j.comgeo.2010.09.010
12. O. Devillers, S. Pion, M. Teillaud, "Walking in a triangulation", *Int. J. Found. Comput. Sci.* 13(2), 181–199, 2002. doi:10.1142/S0129054102001047
13. E. Schönhardt, "Über die Zerlegung von Dreieckspolyedern in Tetraeder", *Math. Ann.* 98, 309–312, 1928. doi:10.1007/BF01451597
14. G. T. Klincsek, "Minimal triangulations of polygonal domains", *Annals of Discrete Mathematics* 9, 121–123, 1980. doi:10.1016/S0167-5060(08)70044-X
15. P.-L. George, H. Borouchaki, E. Saltel, "'Ultimate' robustness in meshing an arbitrary polyhedron", *Int. J. Numer. Meth. Engng* 58(7), 1061–1089, 2003. doi:10.1002/nme.808
16. Y. Wang, K. Yu, H. Ni, B. Wang, H. Si, J. Chen, "Robust constrained tetrahedralization with Steiner-point-free boundaries", *ACM Trans. Graph.* 46(1), 1–15, 2026. doi:10.1145/3829358
17. B. M. Klingner, J. R. Shewchuk, "Aggressive tetrahedral mesh improvement", *Proc. 16th International Meshing Roundtable*, 3–23, 2007. doi:10.1007/978-3-540-75103-8_1
18. R. Seidel, "Small-dimensional linear programming and convex hulls made easy", *Discrete Comput. Geom.* 6, 423–434, 1991. doi:10.1007/BF02574699
