# Planar Advancing-Front Delaunay Triangulator

- **Input:** a target edge length `h`, constant or a function of the position, and a 1D mesh (points and segments) or `TopoDS_Face`s of one plane. Every region can have a material id.
- **Output:** vertices and triangles, counter-clockwise about the normal of the domain. Every triangle has the material id of its region.

## 1. Approach

A valid constrained Delaunay triangulation (CDT) covers the domain at every step. The advancing front only decides *where* the next point goes. A Bowyer–Watson insertion then puts it there \[1\].

![The front at four moments](images/front.svg)

- **The front is implicit.** It is the set of edges that separate unfinished triangles from finished ones or from the boundary. It is read off the triangle states, so there is no front list, no front-intersection test, and no closing step that can fail.
- **The variant not used here** \[2\] grows triangles from the front into empty space. It needs intersection checks and a spatial search structure.

```
triangulate(faces, h):                              // CAD faces: src/occt.cpp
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
segment s     a, b (vertices), edge (id of its curve), w (winding jump, §3)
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

| Constant | Value | Meaning |
| --- | --- | --- |
| `R_LIM` | √½ ≈ 0.7071 | largest circumradius of a DONE triangle, in units of `h` (equilateral: 0.577) |
| `CLEARANCE` | 0.4 | how close a new point may come to a segment, in units of `h` (§7.2) |
| `Options::smoothingSweeps` | 3 | smoothing sweeps; more change almost nothing |
| `Options::maxHalvings` | 20 | how often a piece of an OCC edge may be halved (§3.2) |
| `Options::planeTolerance` | 1e-3 | allowed out-of-plane distance, in units of `h`, or of the domain if that is smaller |
| `SizeField::maxGrowth` | 1.3 | how much longer than its neighbours an edge may be, about (§3.3) |
| `touching` | 1e-7, at most 1e-6 of the smallest `h` at a vertex, at least `err` | vertices and edges that are closer touch each other in a CAD model (§3.1). 1e-7 is `Precision::Confusion()` |
| `err` | 2e-15 · largest number in the formulas of the curves, at most 1e-7 | how wrong the points of CAD edges may be |
| `tol` | 1D mesh: min(1e-12 · largest coordinate, 1e-3 · smallest `h` on the boundary). CAD faces: max(min(max(1e-12 · largest coordinate, 10 · `err`), 1e-3 · shortest segment), `err`) | what is closer counts as one place in the 1D mesh, where that only has to cover rounding errors (§3.2, §5) |

The numbers have limits, too. No coordinate and no `h` may be larger than 1e30, neither `h` nor the domain smaller than 1e-30, and `h` must not be so small that the coordinates are too coarse for it (§4). Within that, all products in the predicates stay far away from overflow and underflow.

## 3. Sample the boundary

### 3.1 Points on the edges

§3.1 and §3.2 are the only OCC code.

```
collect(faces, h):
    edges, verts = TopExp::MapShapes of all faces   // 1-based; orientation is ignored
    look at every face from the side that the normal of the first one points to
    for each edge e that a face f uses, unless it is degenerated or EXTERNAL:
        FORWARD:   left[e] = f                      // WrongLoops if another face is there: they overlap
        REVERSED:  right[e] = f                     // the same
        INTERNAL:  left[e] = right[e] = f           // unless e is on the boundary of a face
    w[e] = 1 if only left[e] is a face, −1 if only right[e] is one, 0 if both are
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
            add n segments with equal shares of N, with this edge, w[e], left[e] and right[e]
```

- **The integral.** If `h` is a constant, the segments have equal arc lengths. For a function, the integral takes steps of `h`/4, and `h` counts as linear in each of them. `splitLongSegments` cuts the segments of a 1D mesh in the same way. It starts from the same end in whichever direction a segment runs, so a side that two regions use in opposite directions gets the same points twice.
- **Another look.** Such a step can meet a small spot that §3.3 has missed. Then `h` is more than twice as large at one end of it as the size at the other end allows. That place becomes a source (§3.3), the domain is looked at again, now with the new points on its boundary, and all edges are cut once more. This is done up to 10 times. Otherwise long and very short segments would be side by side.
- **Use `ceil`, not `round`.** The guarantees in §7.4 need every segment to be at most `h` long.
- **Closed edges** get at least three segments of similar length, so that they enclose something.
- **Corners inside an edge**, such as those of a polyline, are not cut off. A corner is where a curve turns by more than 20° at once and where the way over it is a detour of more than 0.003 `h`. So neither a polygon with many sides that stands for a circle nor a curve that trembles gets more points than `h` asks for.
- **Arc length** comes from a table of points on the curve, dense enough that no chord is longer than 1.002 `h`. `GCPnts_UniformAbscissa` gives the same points but can take a second for one long spline. How long a short piece is (§3.2) is measured on the curve itself.
- **Rounding errors.** The centre of a flat arc is far away, so the points of the arc are less exact than their own coordinates suggest. The same is true of a shape that a `TopLoc_Location` brings back from far away. `err` allows for that.
- **Edge order is irrelevant.** The result is an unordered set of segments, so `BRepTools_WireExplorer` is not needed.
- **Broken edges** are an error, `SamplingFailed`: one that is infinitely long, that does not go through its vertices, or that Open CASCADE cannot evaluate.
- **Versions.** The code compiles unchanged on OCCT 7.6.3 and 8.0.2. Each header has the name of its class.
- **`w` is the winding number left of `a → b` minus the one right of it.** Where it is 0 the domain is on both sides: between two faces, on slits (edges that a face uses in both directions) and on INTERNAL edges. Such segments stay in the mesh as constraints but do not separate inside from outside.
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
    at each point require Σ w of starting segments = Σ w of ending ones   // else OpenBoundary
    c = mean of B.points;  s = one of them;  f = the one that is farthest from s
    require |f − s| ≥ 1e-30                             // else WrongLoops: all points are in one place
    M = the longest of the vectors (f − s) × (p − s)
    require |M| > 1e-12 · |f − s|²                      // else WrongLoops: all points are on a line
    A = ½ Σ_segments w · (a − s) × (b − s)              // 3D area vector: outer loop minus holes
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
- **Faces.** The wanted normal is that of the first face. The surfaces have to be planes too: if one is not a `Geom_Plane`, 9 × 9 of its points are checked. So a dome bounded by a flat circle is refused.
- **`Interior::EvenOdd`.** For a 1D mesh whose segments have no direction, `N` comes from the points alone, and all sums of `w` only have to be even.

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
    s2.w += s.w                                     // directions, turn s around first: −w, left ↔ right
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
            w = Σ w of all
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
                  wind[t] − s.w           if edge i runs s.a → s.b
                  wind[t] + s.w           otherwise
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

With `Interior::EvenOdd`, crossing a segment with odd `w` turns 0 into 1 and 1 into 0. Afterwards every segment gets the direction that it should have had.

**Interfaces** can be given in two ways, which can be mixed:

| | Segments between regions 1 and 2 | `w` |
| --- | --- | --- |
| Lines inside the domain | one, with `matLeft` and `matRight` | 0 |
| A loop around every region, with its material on the left | two in opposite directions with the same `edge`; §5.3 merges them | 1 − 1 = 0 |

Either way an interface is a segment with `w = 0`. No cavity and no flip crosses it, its points do not move, and it is an edge of one triangle on each side. So the mesh conforms to it as it does to the boundary, and from here on every new triangle takes over the material of the ones that it replaces.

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
| Hole tied to the outline by a slit edge, INTERNAL edges and vertices | segments with `w = 0` |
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

**Limits.** `robustness_test.cpp` and `occt_robustness_test.cpp` have a test for each problem that was found by going to the limits: the largest and smallest numbers, an `h` that is far too small, other rounding modes, floating-point traps, little memory, several threads, curves that Open CASCADE cannot evaluate, and shapes that took quadratic time. `fast_math` builds the library within a project that is compiled with `-ffast-math`.

**Random input.** `random_test.cpp` and `occt_random_test.cpp` make up domains: loops on a grid, segments anywhere, regions of any shape, thin layers, plates with holes, overlapping faces cut by `BRepAlgoAPI_BuilderAlgo`, and shapes of any size, at any distance from the origin, with any `h`. Each result must be valid in the sense of the list above, or there must be a good reason for the error. The tests try the same few thousand cases every time. The environment variable `ADELAIDE_TEST_SECONDS` makes each of them go on for that long, and `ADELAIDE_TEST_CASE` is the number of the case to start with.

**Reference numbers** for a plate with two holes, `h` = 1/880 of its length (one core, Release build)

| Quantity | Value |
| --- | --- |
| Time for 1.05 M triangles | boundary 0.004 s, front 1.5 s, smoothing 1.7 s |
| Triangles per cavity | 5.6 on average |
| Edge length | mean 0.999 `h`, standard deviation 0.015 `h` |
| Mean quality | 0.9992 after the front, 0.9996 after smoothing |
| Worst quality | 0.72 after the front, 0.81 after smoothing |
| Interior vertices with 6 neighbours | 99.4 % (65 % with a FIFO queue, 96 % with the shortest front edge first) |

The same for a unit square and `h = 0.0052 + 0.005·sin(200x)·sin(170y)`, which is far steeper than `maxGrowth` allows

| Quantity | Value |
| --- | --- |
| Time | three times as long per triangle; a fifth of that is `splitLongSegments` |
| Edge length | mean 0.95 `h`, standard deviation 0.10 `h` |
| Mean quality | 0.971 |
| Smallest angle | 27° |

## 11. Extensions

- **Curvature:** raise `n` on curved edges, for example to one segment per 30° of turning. Shorter segments never break §7.4. If their ends are sources with that size (§3.3), the triangles next to them grow gradually.
- **Faces in different planes:** keep the samples of the edges in a table for the whole shape, so shared edges get identical points.

## References

1. S. Rebay, "Efficient unstructured mesh generation by means of Delaunay triangulation and Bowyer–Watson algorithm", *J. Comput. Phys.* 106(1), 125–138, 1993. doi:10.1006/jcph.1993.1097
2. D. J. Mavriplis, "An advancing front Delaunay triangulation algorithm designed for robustness", *J. Comput. Phys.* 117(1), 90–101, 1995. doi:10.1006/jcph.1995.1047
3. J. R. Shewchuk, B. C. Brown, "Fast segment insertion and incremental construction of constrained Delaunay triangulations", *Comput. Geom.* 48(8), 554–574, 2015. doi:10.1016/j.comgeo.2015.04.006
4. J. R. Shewchuk, "Adaptive precision floating-point arithmetic and fast robust geometric predicates", *Discrete Comput. Geom.* 18, 305–363, 1997. doi:10.1007/PL00009321
5. N. Amenta, S. Choi, G. Rote, "Incremental constructions con BRIO", *Proc. 19th Annual Symposium on Computational Geometry*, 211–219, 2003. doi:10.1145/777792.777824
6. D. E. Knuth, "Estimating the efficiency of backtrack programs", *Math. Comp.* 29(129), 122–136, 1975. doi:10.1090/S0025-5718-1975-0373371-6
7. P. C. Chen, "Heuristic sampling: a method for predicting the performance of tree searching programs", *SIAM J. Comput.* 21(2), 295–315, 1992. doi:10.1137/0221022
