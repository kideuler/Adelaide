// CAD faces at the limits: curves that go wrong, thin layers, hostile environments, and models that
// could take very long. Most of these went wrong once.
#include "occt_support.hpp"

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomConvert.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <NCollection_Array2.hxx>
#include <Standard_NullValue.hxx>
#include <Standard_OutOfMemory.hxx>
#include <Standard_Version.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TopLoc_Location.hxx>

#include <cfenv>
#include <functional>
#include <limits>

using namespace adelaide;

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

/// A square whose upper side, edge 1, is this curve from (0, 0) to (1, 0).
TopoDS_Face squareUnder(const opencascade::handle<Geom_Curve>& curve, double first = 0,
                        double last = 1)
{
    const TopoDS_Vertex a = vertexAt(0, 0), b = vertexAt(1, 0), c = vertexAt(1, -1),
                        d = vertexAt(0, -1);
    const auto side = [](const TopoDS_Vertex& p, const TopoDS_Vertex& q) {
        const TopoDS_Edge edge = BRepBuilderAPI_MakeEdge(p, q);
        return edge;
    };
    const TopoDS_Edge top = rawEdge(curve, first, last, a, b);
    return rawFace({rawWire({top.Reversed(), side(a, d), side(d, c), side(c, b)})});
}

const std::vector<SizeField> TENTH{0.1, [](Point3) { return 0.1; }}; // a number, and a function

// ---- Curves that go wrong ----

TEST(FaceLimits, CurvesWithoutAnEnd)
{
    for (const double far : {NOT_A_NUMBER, INF, 1e300, 1e155, 1e31})
        for (const SizeField& h : TENTH) {
            SCOPED_TRACE(far);
            const auto check = [&](const TopoDS_Face& face) {
                expectError(ErrorCode::SamplingFailed, "edge 1 is infinitely long or not defined",
                            [&] { triangulate(face, h); });
            };
            check(squareUnder(bezier({{0, 0, 0}, {0.5, far, 0}, {1, 0, 0}})));
            check(squareUnder(bezier({{0, 0, 0}, {0.5, 0.5, 0}, {far, 0, 0}})));
            check(squareUnder(bezier({{0, 0, 0}, {0.5, 0.5, 0}, {1, 0, 0}}), 0, far));
        }
}

TEST(FaceLimits, CurvesThatAreFarTooLong)
{
    const auto curve = [](double y, double x) {
        return bezier({{0, 0, 0}, {0.5, y, 0}, {x, 0, 0}});
    };
    const double seconds = secondsOf([&] {
        for (const TopoDS_Face& face : {squareUnder(curve(1e12, 1)), squareUnder(curve(0.5, 1e29)),
                                        squareUnder(curve(0.5, 1), 0, 1e12)}) {
            expectError(ErrorCode::InvalidInput, "10 million pieces: h is too small",
                        [&] { triangulate(face, 0.1); });
            // The curves of the last two do not end at (1, 0) either.
            EXPECT_THROW(triangulate(face, [](Point3) { return 0.1; }), Error);
        }
    });
    EXPECT_LT(seconds, PATIENCE);
}

TEST(FaceLimits, CurvesThatMissTheirVertices)
{
    const Handle(Geom_Curve) curve = bezier({{0, 0, 0}, {0.5, 0.5, 0}, {1, 0, 0}});
    TopoDS_Edge edge = line({0, 0, 0}, {1, 0, 0});
    const TopoDS_Vertex inside = TopoDS::Vertex(vertexAt(0.5, 0).Oriented(TopAbs_INTERNAL));
    edge.Free(true);
    BRep_Builder builder;
    builder.Add(edge, inside);
    const auto triangle = [&](double parameter) {
        builder.UpdateVertex(inside, parameter, edge, 1e-7);
        return rawFace({wireOf({edge, line({1, 0, 0}, {1, 1, 0}), line({1, 1, 0}, {0, 0, 0})})});
    };
    for (const SizeField& h : TENTH) {
        const auto check = [&](const TopoDS_Face& face) {
            expectError(ErrorCode::SamplingFailed, "edge 1 does not go through its vertices",
                        [&] { triangulate(face, h); });
        };
        check(squareUnder(curve, 0, 0.7)); // ends too early
        check(squareUnder(curve, 0.2, 1)); // starts too late
        check(squareUnder(new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 0, 3)); // ends too late
        check(triangle(0.8));
        check(triangle(7));
        check(triangle(NOT_A_NUMBER));
        EXPECT_NO_THROW(triangulate(triangle(0.5), h));
    }
}

TEST(FaceLimits, VerticesThatAreNowhere)
{
    for (const double far : {NOT_A_NUMBER, INF, 1e200}) {
        const TopoDS_Vertex a = vertexAt(0, 0), b = vertexAt(1, 0), c = vertexAt(far, 1);
        const auto ray = [](double x, double y, double dx, double dy) -> Handle(Geom_Curve) {
            return new Geom_Line(gp_Pnt(x, y, 0), gp_Dir(dx, dy, 0));
        };
        const TopoDS_Face face = rawFace(
            {rawWire({rawEdge(ray(0, 0, 1, 0), 0, 1, a, b), rawEdge(ray(1, 0, 0, 1), 0, 1, b, c),
                      rawEdge(ray(1, 1, -1, -1), 0, std::sqrt(2), c, a)})});
        // The function must not be asked for its value there.
        const auto h = [](Point3 p) {
            EXPECT_TRUE(std::abs(p.x) < 10);
            return 0.1;
        };
        expectError(ErrorCode::SamplingFailed, "not a number up to 1e30",
                    [&] { triangulate(face, h); });
        expectError(ErrorCode::SamplingFailed, "not a number up to 1e30",
                    [&] { sampleFace(face, h); });
    }
}

/// Half of the unit circle, from (1, 0) to (-1, 0). It cannot be evaluated more often than this:
/// then something is wrong with it, or there is no memory left.
class FaultyArc : public Geom_Curve {
public:
    explicit FaultyArc(int most, bool isMemoryShort = false)
        : left_(most), isMemoryShort_(isMemoryShort)
    {}
    int left() const { return left_; }

    double FirstParameter() const override { return 0; }
    double LastParameter() const override { return PI; }
    double ReversedParameter(double u) const override { return PI - u; }
    bool IsClosed() const override { return false; }
    bool IsPeriodic() const override { return false; }
    bool IsCN(int) const override { return true; }
    GeomAbs_Shape Continuity() const override { return GeomAbs_CN; }
    void Reverse() override {}
    void Transform(const gp_Trsf&) override {}
    Handle(Geom_Geometry) Copy() const override { return new FaultyArc(left_, isMemoryShort_); }
#if OCC_VERSION_HEX >= 0x080000
    gp_Pnt EvalD0(double u) const override { return at(u); }
    Geom_Curve::ResD1 EvalD1(double u) const override { return {at(u), derivative(u, 1)}; }
    Geom_Curve::ResD2 EvalD2(double u) const override
    {
        return {at(u), derivative(u, 1), derivative(u, 2)};
    }
    Geom_Curve::ResD3 EvalD3(double u) const override
    {
        return {at(u), derivative(u, 1), derivative(u, 2), derivative(u, 3)};
    }
    gp_Vec EvalDN(double u, int n) const override { return derivative(u, n); }
#else
    void D0(double u, gp_Pnt& p) const override { p = at(u); }
    void D1(double u, gp_Pnt& p, gp_Vec& a) const override { D0(u, p), a = derivative(u, 1); }
    void D2(double u, gp_Pnt& p, gp_Vec& a, gp_Vec& b) const override
    {
        D1(u, p, a), b = derivative(u, 2);
    }
    void D3(double u, gp_Pnt& p, gp_Vec& a, gp_Vec& b, gp_Vec& c) const override
    {
        D2(u, p, a, b), c = derivative(u, 3);
    }
    gp_Vec DN(double u, int n) const override { return derivative(u, n); }
#endif

private:
    gp_Pnt at(double u) const
    {
        if (left_-- <= 0) {
            if (isMemoryShort_) throw Standard_OutOfMemory();
            throw Standard_NullValue("this curve is worn out");
        }
        return {std::cos(u), std::sin(u), 0};
    }
    static gp_Vec derivative(double u, int n)
    {
        return {std::cos(u + n * PI / 2), std::sin(u + n * PI / 2), 0};
    }

    mutable int left_;
    const bool isMemoryShort_;
};

TEST(FaceLimits, CurveThatCannotAlwaysBeEvaluated)
{
    // Whenever that happens, it must come out as an Error.
    const TopoDS_Vertex a = vertexAt(1, 0), b = vertexAt(-1, 0);
    const TopoDS_Edge base = BRepBuilderAPI_MakeEdge(b, a);
    const auto halfDisk = [&](const opencascade::handle<FaultyArc>& arc) {
        return rawFace({rawWire({rawEdge(arc, 0, PI, a, b), base})});
    };
    for (const SizeField& h : {SizeField(0.5), SizeField([](Point3) { return 0.5; })}) {
        constexpr int MANY = 1000000;
        const Handle(FaultyArc) arc = new FaultyArc(MANY);
        checkMesh(triangulate(halfDisk(arc), h), 0.5 * polygonArea(14, 1), 1);
        const int needed = MANY - arc->left();
        EXPECT_GT(needed, 50);
        for (int most = 0; most < needed; ++most) {
            expectError(ErrorCode::SamplingFailed, "Open CASCADE",
                        [&] { triangulate(halfDisk(new FaultyArc(most)), h); });
            EXPECT_THROW(triangulate(halfDisk(new FaultyArc(most, true)), h), std::bad_alloc);
        }
    }
}

TEST(FaceLimits, SurfaceThatCannotBeEvaluated)
{
    // An offset surface of a surface that is only a line: Open CASCADE finds no normal.
    NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
    for (int i = 1; i <= 2; ++i)
        for (int j = 1; j <= 2; ++j) poles(i, j) = gp_Pnt(i, 0, 0);
    const Handle(Geom_Surface) surface = new Geom_OffsetSurface(new Geom_BezierSurface(poles), 1);
    TopoDS_Face face;
    BRep_Builder builder;
    builder.MakeFace(face, surface, 1e-7);
    builder.Add(face, rectangleWire(0, 0, 1, 1));
    expectError(ErrorCode::SamplingFailed, "Open CASCADE cannot evaluate",
                [&] { triangulate(face, 0.1); });
}

// ---- Numbers ----

TEST(FaceLimits, FarFromTheOrigin)
{
    // A square that is not parallel to any axis.
    const auto squareAt = [](double far) {
        gp_Trsf tilt, there;
        tilt.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 2, 3)), 1);
        there.SetTranslation(gp_Vec(far, -0.5 * far, 0.7 * far));
        const TopoDS_Face square = faceOf(rectangleWire(0, 0, 1, 1));
        return TopoDS::Face(BRepBuilderAPI_Transform(square, there * tilt, true).Shape());
    };
    for (const double far : {1e3, 1e9, 5e10}) { // there the coordinates are multiples of 1e-5
        SCOPED_TRACE(far);
        const TriMesh mesh = triangulate(squareAt(far), 0.1);
        EXPECT_NEAR(areaOf(mesh), 1, 1e-3);
        EXPECT_NEAR(double(mesh.segments.size()), 40, 4);
        EXPECT_GT(measure(mesh).minAngle, 30);
    }
    for (const double far : {1e12, 1e15}) {
        SCOPED_TRACE(far);
        expectError(ErrorCode::InvalidInput, "h is too small for coordinates as large as these",
                    [&] { triangulate(squareAt(far), 0.1); });
    }
}

TEST(FaceLimits, AnyPlaneTolerance)
{
    const TopoDS_Face face = faceOf(rectangleWire(0, 0, 1, 1));
    Options options;
    options.planeTolerance = INF;
    checkMesh(triangulate(face, 0.2, options), 1, 1);
    for (const double tolerance : {-1.0, NOT_A_NUMBER}) {
        options.planeTolerance = tolerance;
        expectError(ErrorCode::InvalidInput, "planeTolerance must be 0 or more",
                    [&] { triangulate(face, 0.2, options); });
    }
}

TEST(FaceLimits, FacesWithoutEdges)
{
    const TopoDS_Face plane = rawFace({}), dot = faceOf(wireOf({circleEdge(0, 0, 1e-8)}));
    for (const TopoDS_Face& face : {plane, dot})
        expectError(ErrorCode::InvalidInput, "the faces have no edges",
                    [&] { triangulate(face, 0.1); });
    EXPECT_NEAR(areaOf(triangulate(dot, 1e-9)), PI * 1e-16, 1e-17); // edges this short count now
}

TEST(FaceLimits, FarTooSmallSizes)
{
    // The answer must come before there are millions of points on the edges.
    const TopoDS_Face square = faceOf(rectangleWire(0, 0, 1, 1)),
                      disk = faceOf(wireOf({circleEdge(0, 0, 1)}));
    const double seconds = secondsOf([&] {
        for (const TopoDS_Face& face : {square, disk}) {
            for (const double h : {1e-6, 1e-9, 1e-30})
                expectError(ErrorCode::InvalidInput, h > 1e-7 ? "triangles" : "10 million pieces",
                            [&] { triangulate(face, h); });
            for (const double h : {1e-6, 1e-9, 1e-30})
                expectError(ErrorCode::InvalidInput, "h is too small",
                            [&] { triangulate(face, [h](Point3) { return h; }); });
        }
    });
    EXPECT_LT(seconds, PATIENCE);
}

TEST(FaceLimits, SpotsThatOnlyTheCutsOfAnEdgeFind)
{
    const TopoDS_Face disk = faceOf(wireOf({circleEdge(0, 0, 1)}));
    const auto spot = [](double r, double size) {
        return [=](Point3 p) { return length(p, {std::cos(0.3), std::sin(0.3)}) < r ? size : 0.1; };
    };
    for (const double r : {0.01, 0.002, 0.0005}) {
        SCOPED_TRACE(r);
        const TriMesh mesh = triangulate(disk, spot(r, 0.05 * r));
        checkMesh(mesh, areaOf(mesh), 1);
        checkSizes(mesh, 0.3);
        EXPECT_LT(mesh.segments.size(), 160);
    }
    // There are 200 000 points in this one, and each triangle between them has a small part of it.
    const double seconds = secondsOf([&] {
        expectError(ErrorCode::InvalidInput, "far too many triangles",
                    [&] { triangulate(disk, spot(0.003, 3e-8)); });
    });
    EXPECT_LT(seconds, 0.5 * PATIENCE);
}

TEST(FaceLimits, FunctionsThatAreNotPositive)
{
    const TopoDS_Face face = faceOf(rectangleWire(0, 0, 1, 1));
    const auto message = [&](const SizeField& h, const std::string& text) {
        expectError(ErrorCode::InvalidInput, text, [&] { triangulate(face, h); });
        expectError(ErrorCode::InvalidInput, text, [&] { sampleFace(face, h); });
    };
    message([](Point3 p) { return 1 - p.x; }, "h must be positive, but is 0 at (1, 0, 0)");
    message([](Point3 p) { return p.x < 0.4 || p.x > 0.6 ? 0.1 : -1; },
            "h must be positive, but is -1");
    message([](Point3) { return NOT_A_NUMBER; }, "h must be positive, but is nan at (");
}

TEST(FaceLimits, FarTooManyHalvings)
{
    // Arcs that cross cannot be kept apart, however often they are halved.
    const auto lens = [](double height, double depth) {
        return faceOf(wireOf(
            {arc({2, 0, 0}, {1, height, 0}, {0, 0, 0}), arc({0, 0, 0}, {1, depth, 0}, {2, 0, 0})}));
    };
    Options options;
    options.maxHalvings = std::numeric_limits<int>::max();
    EXPECT_LT(secondsOf([&] {
                  expectError(ErrorCode::Crossing, "crosses or covers", [&] {
                      triangulate({{lens(0.3, -1), 1}, {lens(1, 0.29999999), 2}}, 0.1, options);
                  });
              }),
              PATIENCE);
}

// ---- Hostile environments ----

/// What must work whatever the state of the processor is. Shapes are made before that is changed.
void runInAnyEnvironment(const std::function<void(const std::function<void()>&)>& inEnvironment)
{
    const TopoDS_Face plate = faceOf(rectangleWire(-1, -1, 1, 1), {circleWire(0.3, 3, 1)}),
                      ring = faceOf(circleWire(1, 1, 1), {circleWire(1 - 1e-4, 4, 2)});
    const SizeField fine([](Point3 p) { return 0.05 + 0.1 * p.x * p.x; });
    const TriMesh before[]{triangulate(plate, 0.1), triangulate(ring, 0.1),
                           triangulate(ring, fine)};
    TriMesh after[3];
    inEnvironment([&] {
        after[0] = triangulate(plate, 0.1);
        after[1] = triangulate(ring, 0.1);
        after[2] = triangulate(ring, fine);
    });
    for (int k = 0; k < 3; ++k) EXPECT_TRUE(isSame(before[k], after[k]));

    // Numbers that are easily compared or computed with the wrong way.
    const TopoDS_Face far = squareUnder(bezier({{0, 0, 0}, {0.5, 1e300, 0}, {1, 0, 0}}));
    Options options;
    options.planeTolerance = NOT_A_NUMBER;
    int errors = 0;
    inEnvironment([&] {
        const auto expect = [&](const auto& run) {
            try {
                run();
            } catch (const Error&) {
                ++errors;
            }
        };
        expect([&] { triangulate(plate, NOT_A_NUMBER); });
        expect([&] { triangulate(plate, [](Point3) { return NOT_A_NUMBER; }); });
        expect([&] { triangulate(plate, 0.1, options); });
        expect([&] { triangulate(far, 0.1); });
        expect([&] { sampleFace(ring, 0.1, options); });
    });
    EXPECT_EQ(errors, 5);
}

TEST(FaceLimits, OtherRoundingModes)
{
    for (const int mode : {FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO}) {
        SCOPED_TRACE(mode);
        runInAnyEnvironment([&](const std::function<void()>& run) {
            std::fesetround(mode);
            run();
            const int now = std::fegetround();
            std::fesetround(FE_TONEAREST);
            EXPECT_EQ(now, mode);
        });
    }
}

#ifdef __GLIBC__
TEST(FaceLimits, FloatingPointTraps)
{
    // As after OSD::SetSignal(true). Then a wrong operation would end the program.
    constexpr int TRAPS = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;
    if (feenableexcept(TRAPS) < 0) GTEST_SKIP() << "this processor cannot do that";
    fedisableexcept(TRAPS);
    runInAnyEnvironment([&](const std::function<void()>& run) {
        std::feclearexcept(FE_ALL_EXCEPT);
        feenableexcept(TRAPS);
        run();
        EXPECT_EQ(fegetexcept(), TRAPS);
        fedisableexcept(TRAPS);
    });
}
#endif

TEST(FaceLimits, StoppedAtAnyTime)
{
    const TopoDS_Shape drilled =
        BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(gp_Pnt(-1, -1, 0), gp_Pnt(1, 1, 0.5)).Shape(),
                        BRepPrimAPI_MakeCylinder(0.4, 2).Shape())
            .Shape();
    const TopoDS_Wire disk = circleWire(0.3, 3, 1, -0.5);
    const std::vector<MaterialFace> faces{{faceOf(rectangleWire(-1, -1, 1, 1), {disk}), 1},
                                          {faceOf(disk), 2}};
    const TopoDS_Face ring = faceOf(circleWire(1, 1, 1), {circleWire(1 - 1e-3, 4, 2)});
    const SizeField fine([](Point3 p) { return 0.1 + 0.1 * p.x * p.x; });
    checkStops([&] { return triangulate(drilled, 0.3); });
    checkStops([&] { return triangulate(drilled, fine); });
    checkStops([&] { return triangulate(faces, 0.2); });
    checkStops([&] { return triangulate(ring, fine); });

    Options options;
    options.shouldStop = [] { return true; };
    for (const std::function<void()>& run : std::vector<std::function<void()>>{
             [&] { triangulate(ring, 1, options); },
             [&] { triangulate(faces, 1, options); },
             [&] { triangulate(drilled, 1, options); },
             [&] { sampleFace(ring, 1, options); },
             [&] { sampleFaces(faces, 1, options); },
         })
        expectError(ErrorCode::Stopped, "shouldStop returned true", run);
}

TEST(FaceLimits, SeveralThreads)
{
    // They share the faces.
    const TopoDS_Edge spline =
        splineEdge({{0.4, 0, 0}, {0.8, 0.1, 0}, {0.6, 0.5, 0}, {0.3, 0.3, 0}});
    const TopoDS_Wire hole = wireOf({spline}), disk = circleWire(0.3, 3, 1, -0.5);
    const std::vector<MaterialFace> faces{{faceOf(rectangleWire(-1, -1, 1, 1), {hole, disk}), 1},
                                          {faceOf(disk), 2}};
    const SizeField fine([](Point3 p) { return 0.02 + 0.1 * p.x * p.x; });
    checkThreads([&] { return triangulate(faces, 0.05); });
    checkThreads([&] { return triangulate(faces, fine); });
}

// ---- Thin layers ----

/// A ring that is so thick, between circles that may be split into arcs.
TriMesh ringMesh(double gap, double h, int outer = 1, int inner = 1)
{
    const TopoDS_Face ring = faceOf(circleWire(1, outer, 0.3), {circleWire(1 - gap, inner, 0)});
    TriMesh mesh = triangulate(ring, h);
    SCOPED_TRACE("a ring");
    const double area = PI * gap * (2 - gap), found = areaOf(mesh);
    checkMesh(mesh, found, 0);
    EXPECT_LT(found, 1.26 * area);
    EXPECT_GT(found, 0.4 * area);
    return mesh;
}

TEST(ThinLayers, CirclesThatStartElsewhere)
{
    // The segments of one circle must not reach much farther out than those of the other one.
    for (const double gap : {1e-3, 1e-4, 1e-6})
        for (const double h : {0.1, 1.0}) {
            SCOPED_TRACE(gap);
            ringMesh(gap, h);
        }
}

TEST(ThinLayers, CirclesOfManyArcs)
{
    for (const double gap : {1e-2, 1e-4, 1e-6})
        for (const int outer : {1, 4, 100})
            for (const int inner : {1, 4, 100}) {
                SCOPED_TRACE(std::to_string(outer) + " and " + std::to_string(inner) + " arcs");
                ringMesh(gap, 3, outer, inner);
            }
}

TEST(ThinLayers, ManyHalvings)
{
    // Segments 2000 times shorter than h are needed here. That works without other options.
    const TriMesh mesh = ringMesh(1e-6, 5);
    EXPECT_GT(mesh.segments.size(), 2 * PI / std::sqrt(8e-6));
}

TEST(ThinLayers, RoundHoleWithANarrowOpening)
{
    // A single segment across the opening would fill the hole, which is half of the square.
    const double r = std::hypot(0.1, 0.8);
    const gp_Pnt a(0.1, 1, 0), b(-0.1, 1, 0), bottom(0, 0.2 - r, 0);
    const TopoDS_Face face = faceOf(
        wireOf({line({-1, -1, 0}, {1, -1, 0}), line({1, -1, 0}, {1, 1, 0}), line({1, 1, 0}, a),
                arc(a, bottom, b), line(b, {-1, 1, 0}), line({-1, 1, 0}, {-1, -1, 0})}));
    ASSERT_NEAR(areaOf(face), 1.96, 0.01);
    const double found = areaOf(triangulate(face, 10));
    EXPECT_LT(found, 1.25 * areaOf(face));
    EXPECT_GT(found, 0.9 * areaOf(face));
}

TEST(ThinLayers, CurveThatTouchesItsChordInTheMiddle)
{
    // The curve has two bays of the same size. A single segment instead of it would add 40 percent.
    const Handle(Geom_Curve) curve =
        bezier({{0, 0, 0}, {0.25, -0.18, 0}, {0.5, 0.24, 0}, {0.75, -0.18, 0}, {1, 0, 0}});
    const gp_Pnt a(0, 0, 0), b(1, 0, 0), c(1, -0.084, 0), d(0, -0.084, 0);
    const TopoDS_Face face =
        faceOf(wireOf({BRepBuilderAPI_MakeEdge(curve), line(b, c), line(c, d), line(d, a)}));
    ASSERT_NEAR(areaOf(face), 0.06, 1e-9);
    EXPECT_LT(areaOf(triangulate(face, 10)), 1.25 * 0.06);
}

TEST(ThinLayers, CurveThroughOnePointTwice)
{
    // A line inside a square, with a loop at (0.5, 0.375). That must not become a single segment.
    TopoDS_Edge edge =
        BRepBuilderAPI_MakeEdge(bezier({{0, 0, 0}, {3, 2, 0}, {-2, 2, 0}, {1, 0, 0}}));
    for (const double sign : {-1, 1}) addVertex(edge, 0.5 + sign * std::sqrt(3) / 4);
    BRep_Builder builder;
    TopoDS_Face face = faceOf(rectangleWire(-1, -1, 2, 2));
    TopoDS_Wire wire;
    builder.MakeWire(wire);
    builder.Add(wire, edge.Oriented(TopAbs_INTERNAL));
    builder.Add(face, wire);
    for (const double h : {10.0, 0.1}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(face, h);
        checkMesh(mesh, 9, 1);
        const auto lines = std::count_if(mesh.segments.begin(), mesh.segments.end(),
                                         [](const Segment& s) { return s.side == 0; });
        EXPECT_GE(lines, 5);
    }
}

TEST(ThinLayers, SeveralVerticesAtTheEndOfAnEdge)
{
    // They are all in one place, or nearly so, and must become one point.
    for (const double where : {0.0, 1.0})
        for (const double beside : {0.0, 2e-8}) {
            SCOPED_TRACE(beside);
            TopoDS_Edge edge =
                BRepBuilderAPI_MakeEdge(bezier({{1, 0, 0}, {0.7, 1, 0}, {0.1, 1, 0}, {0, 0, 0}}));
            for (int k = 0; k < 3; ++k) addVertex(edge, std::abs(where - k * beside));
            const TopoDS_Face face = rawFace({wireOf({line({0, 0, 0}, {1, 0, 0}), edge})});
            EXPECT_EQ(triangulate(face, 10).segments.size(), 3u);
            const TriMesh mesh = triangulate(face, 0.05);
            EXPECT_GT(measure(mesh).minAngle, 20);
        }
}

TEST(ThinLayers, WavesThatFollowEachOther)
{
    // A layer between two copies of a curve. To see what is between the curve and a segment, one
    // has to know the length of the curve very well.
    struct Case {
        double height, gap, h, least, x, y; // of the wave, and h with its least value at (x, y)
    };
    for (const Case& c : {Case{0.923653687, 5.2033047e-5, 1.55613405, 0.40027783, -0.35, 0.12},
                          Case{0.969588551, 2.54325539e-5, 1.65230700, 0.09458707, 1.13, 0.70},
                          Case{0.424451429, 1.18376206e-5, 2.01781478, 0.19079790, 2, -0.42}}) {
        SCOPED_TRACE(c.height);
        const auto wave = [&](double shift) {
            const Handle(TColgp_HArray1OfPnt) points = new TColgp_HArray1OfPnt(1, 6);
            for (int k = 0; k < 6; ++k)
                points->SetValue(k + 1, {double(k), (k % 2 ? c.height : -c.height) + shift, 0});
            GeomAPI_Interpolate curve(points, false, 1e-9);
            curve.Perform();
            return TopoDS_Edge(BRepBuilderAPI_MakeEdge(curve.Curve()));
        };
        const TopoDS_Face layer =
            faceOf(wireOf({wave(0), line({5, c.height, 0}, {5, c.height + c.gap, 0}), wave(c.gap),
                           line({0, c.gap - c.height, 0}, {0, -c.height, 0})}));
        for (int k = 0; k < 20; ++k) { // the segments start and end elsewhere each time
            const double most = c.h * (1 - 0.02 * k);
            const TriMesh mesh = triangulate(layer, [&](Point3 p) {
                return std::min(most, c.least + 0.3 * std::hypot(p.x - c.x, p.y - c.y));
            });
            EXPECT_NEAR(areaOf(mesh), 5 * c.gap, 1.3 * c.gap);
        }
    }
}

// ---- Cusps, where two curves touch and what is between them gets infinitely thin ----

/// h is this small at (1, 0), and grows with the distance from there.
SizeField fineAtTheCusp(double least)
{
    return [=](Point3 p) { return std::min(0.3, least + 0.3 * std::hypot(p.x - 1, p.y)); };
}

/// Triangulates these faces with smaller and smaller triangles at (1, 0). Each material must cover
/// as much as it should, up to this part of it.
void checkCusps(const std::vector<MaterialFace>& faces, double error = 0.2)
{
    std::map<int, double> expected;
    for (const MaterialFace& f : faces) expected[f.matID] += areaOf(f.face);
    for (const double least : {1e-2, 1e-4, 1e-6, 1e-8, 1e-10}) {
        SCOPED_TRACE(least);
        const TriMesh mesh = triangulate(faces, fineAtTheCusp(least));
        checkMesh(mesh, areaOf(mesh), ANY);
        const std::map<int, double> found = areas(mesh);
        ASSERT_EQ(found.size(), expected.size());
        for (const auto& [mat, area] : expected) EXPECT_NEAR(found.at(mat), area, error * area);
    }
}

/// Two circles through the same vertex at (1, 0). The radii are 1 and a little less.
struct TouchingCircles {
    TopoDS_Wire outer, inner;

    explicit TouchingCircles(double gap)
    {
        const TopoDS_Vertex tip = vertexAt(1, 0);
        const auto circle = [&](double r) {
            const gp_Ax2 axes(gp_Pnt(1 - r, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
            return wireOf({BRepBuilderAPI_MakeEdge(gp_Circ(axes, r), tip, tip)});
        };
        outer = circle(1);
        inner = circle(1 - gap);
    }
};

/// Around the origin, and larger than the shapes in it.
TopoDS_Wire frame() { return rectangleWire(-2, -2, 2, 2); }

TEST(Cusps, CrescentBetweenTwoCircles)
{
    for (const double gap : {0.3, 1e-2, 1e-4, 1e-6}) {
        SCOPED_TRACE(gap);
        const TouchingCircles circles(gap);
        const TopoDS_Face crescent = faceOf(circles.outer, {circles.inner});
        checkCusps({{crescent, 1}});
        checkCusps({{crescent, 1}, {faceOf(circles.inner), 2}});
    }
}

TEST(Cusps, GapBetweenTwoFaces)
{
    for (const double gap : {0.3, 1e-2, 1e-4, 1e-6}) {
        SCOPED_TRACE(gap);
        const TouchingCircles circles(gap);
        const TopoDS_Face plate = faceOf(frame(), {circles.outer}), disk = faceOf(circles.inner);
        checkCusps({{plate, 1}, {disk, 2}});
        checkCusps({{plate, 1}, {disk, 1}});
    }
}

TEST(Cusps, LensBetweenFlatArcs)
{
    // The centers of the arcs are up to 500 000 away, so the points are not so exact.
    const TopoDS_Vertex a = vertexAt(-0.8, -0.6), b = vertexAt(1, 0);
    const auto arcThrough = [&](double height) { // over the middle
        return arcBetween(a, {0.1 - 0.3 * height, -0.3 + 0.9 * height, 0}, b);
    };
    for (const double height : {0.3, 1e-3, 1e-5, 1e-6}) {
        SCOPED_TRACE(height);
        const TopoDS_Edge low = arcThrough(-0.7 * height), high = arcThrough(height);
        const TopoDS_Wire outline = rawWire({low, high.Reversed()});
        const TopoDS_Face lens = rawFace({outline}), plate = rawFace({frame(), outline.Reversed()});
        checkCusps({{lens, 1}});
        checkCusps({{plate, 1}});
        checkCusps({{plate, 1}, {lens, 2}});
    }
}

TEST(Cusps, DropWithASingleEdge)
{
    // The curve starts and ends in the cusp. How wide it opens there: not at all, or a little.
    for (const double open : {0.0, 1e-6, 1e-3}) {
        SCOPED_TRACE(open);
        const TopoDS_Wire outline = wireOf({BRepBuilderAPI_MakeEdge(bezier({{1, 0, 0},
                                                                            {0.5, open, 0},
                                                                            {-0.2, 1, 0},
                                                                            {-0.2, -1, 0},
                                                                            {0.5, -open, 0},
                                                                            {1, 0, 0}}))});
        const TopoDS_Face drop = faceOf(outline), plate = faceOf(frame(), {outline});
        checkCusps({{drop, 1}});
        checkCusps({{plate, 1}});
        checkCusps({{plate, 1}, {drop, 2}});
    }
}

TEST(Cusps, SmallPartsOfLargeCurves)
{
    // A layer between the first bit of a curve and its tangent there. What the curve is made of is
    // so large that its points are not so exact.
    const double r = 3e5;
    const gp_Ax2 axes(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(0.8, 0.6, 0));
    const Handle(Geom_Curve) circle = new Geom_Circle(axes, r),
                             bow = bezier({{-r, 0, 0}, {0, r, 0}, {r, 0.3 * r, 0}});
    const std::map<std::string, Handle(Geom_Curve)> curves{
        {"circle", circle},
        {"ellipse", new Geom_Ellipse(axes, r, 0.5 * r)},
        {"hyperbola", new Geom_Hyperbola(axes, r, r)},
        {"parabola", new Geom_Parabola(axes, r)},
        {"Bezier curve", bow},
        {"spline", GeomConvert::CurveToBSplineCurve(bow)},
        {"trimmed curve", new Geom_TrimmedCurve(circle, 0, 1)},
        {"offset curve", new Geom_OffsetCurve(circle, 0.1 * r, gp_Dir(0, 0, 1))}};
    for (const auto& [name, curve] : curves) {
        SCOPED_TRACE(name);
        const double start = 0.3;
        gp_Pnt p;
        gp_Vec speed;
        curve->D1(start, p, speed);
        curve->Translate(gp_Vec(p, gp_Pnt(1, 0, 0)));
        const double end = start + 1 / speed.Magnitude();
        const gp_Pnt last = curve->Value(end),
                     beside = gp_Pnt(1, 0, 0).Translated(speed.Normalized());
        const TopoDS_Vertex tip = vertexAt(1, 0), a = vertexAt(last.X(), last.Y()),
                            b = vertexAt(beside.X(), beside.Y());
        checkCusps(
            {{faceOf(wireOf({BRepBuilderAPI_MakeEdge(curve, tip, a, start, end),
                             BRepBuilderAPI_MakeEdge(a, b), BRepBuilderAPI_MakeEdge(b, tip)})),
              1}},
            0.3);
    }
}

TEST(Cusps, ShapesThatWereMovedFromFarAway)
{
    // They were made there and got a location. So all points have rounding errors.
    const TouchingCircles circles(1e-3);
    for (const double far : {1e2, 1e4, 1e6}) {
        SCOPED_TRACE(far);
        gp_Trsf there, back;
        there.SetTranslation(gp_Vec(0.6 * far, 0.8 * far, 0));
        back.SetTranslation(gp_Vec(-0.6 * far, -0.8 * far, 0));
        const TopLoc_Location home(back);
        std::vector<MaterialFace> faces{{faceOf(frame(), {circles.outer}), 1},
                                        {faceOf(circles.outer, {circles.inner}), 2},
                                        {faceOf(circles.inner), 3}};
        BRep_Builder builder;
        TopoDS_Compound all;
        builder.MakeCompound(all);
        for (const MaterialFace& f : faces) builder.Add(all, f.face);
        BRepBuilderAPI_Transform moved(all, there, true);
        for (MaterialFace& f : faces)
            f.face = TopoDS::Face(moved.ModifiedShape(f.face).Moved(home));
        checkCusps(faces);
    }
}

TEST(Cusps, FarFromTheOrigin)
{
    // The two curves are closer to each other than the steps between the coordinates.
    for (const double gap : {1e-3, 1.5641e-5, 1e-6}) {
        const TouchingCircles circles(gap);
        const TopoDS_Face crescent = faceOf(circles.outer, {circles.inner});
        for (const double far : {10.0, 100.0, 1e4}) {
            SCOPED_TRACE(far);
            gp_Trsf there;
            there.SetTranslation(gp_Vec(0.9 * far, -0.5 * far, 0));
            const TopoDS_Face moved =
                TopoDS::Face(BRepBuilderAPI_Transform(crescent, there, true).Shape());
            for (int k = 0; k < 10; ++k) {
                const double least = 1e-7 * (1 + 0.2 * k);
                const TriMesh mesh = triangulate(moved, [=](Point3 p) {
                    return std::min(0.1266,
                                    least + 0.3 * std::hypot(p.x - 0.9 * far - 1, p.y + 0.5 * far));
                });
                EXPECT_NEAR(areaOf(mesh), 2 * PI * gap, 0.4 * PI * gap);
            }
        }
    }
}

TEST(Cusps, ManyPointsOnlyWhereTheyAreNeeded)
{
    // Only near the cusp are the curves so close to each other that the segments have to be very
    // short. That must not make them short everywhere, and the crescent must not get thicker.
    const double gap = 5.9e-5;
    const TouchingCircles circles(gap);
    const TriMesh mesh = triangulate(faceOf(circles.outer, {circles.inner}), 0.35);
    EXPECT_NEAR(areaOf(mesh), 2 * PI * gap, 0.6 * PI * gap);
    EXPECT_LT(mesh.segments.size(), 5000u);
}

// ---- Speed ----

TEST(FaceSpeed, ManyEdgesInOneVertex)
{
    const int n = 8000;
    const TopoDS_Vertex center = vertexAt(0, 0);
    std::vector<TopoDS_Shape> edges; // of thin petals around it
    for (int k = 0; k < n; ++k) {
        const double angle = 2 * PI * k / n, width = PI / (2 * n);
        const auto side = [&](double a) {
            return gp_Pnt(1.5 * std::cos(angle + a), 1.5 * std::sin(angle + a), 0);
        };
        const TopoDS_Vertex tip = vertexAt(3 * std::cos(angle), 3 * std::sin(angle));
        edges.push_back(arcBetween(center, side(-width), tip));
        edges.push_back(arcBetween(tip, side(width), center));
    }
    const TopoDS_Face flower = rawFace({rawWire(edges)});
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(flower, 10); }), PATIENCE);
    EXPECT_EQ(mesh.triangles.size(), 2u * n);
}

TEST(FaceSpeed, ManyEdgesBetweenTwoVertices)
{
    const int n = 800;
    const TopoDS_Vertex a = vertexAt(0, 0), b = vertexAt(1, 0);
    std::vector<TopoDS_Edge> arcs;
    for (int k = 0; k <= n; ++k) arcs.push_back(arcBetween(a, {0.5, 0.1 + 0.5 * k / n, 0}, b));
    std::vector<MaterialFace> crescents;
    for (int k = 0; k < n; ++k)
        crescents.push_back({rawFace({rawWire({arcs[k], arcs[k + 1].Reversed()})}), k + 1});
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(crescents, 0.1); }), PATIENCE);
    EXPECT_EQ(areas(mesh).size(), std::size_t(n));
}

TEST(FaceSpeed, EdgeWithManyCorners)
{
    const int n = 40000;
    std::vector<gp_Pnt> points;
    for (int k = 0; k <= n; ++k) points.push_back({double(k) / n, 0.1 * (k % 2), 0});
    const TopoDS_Face saw =
        rawFace({wireOf({polylineEdge(points), line({1, 0, 0}, {1, 1, 0}),
                         line({1, 1, 0}, {0, 1, 0}), line({0, 1, 0}, {0, 0, 0})})});
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(saw, 0.1); }), PATIENCE);
    checkMesh(mesh, 0.95, 1);
    EXPECT_GE(mesh.segments.size(), std::size_t(n));
}

TEST(FaceSpeed, StackOfThinLayers)
{
    // Rings around a disk with a spot that touches its edge almost. All of their circles need as
    // many segments there as the innermost one, and pass that on from one to the next.
    const int n = 100;
    const double gap = 1e-4, angle = PI / 63, r = 0.02, away = 1 - 0.0005 - r;
    const TopoDS_Edge spot = circleEdge(away * std::cos(angle), away * std::sin(angle), r);
    std::vector<TopoDS_Edge> circles;
    for (int k = 0; k <= n; ++k) circles.push_back(circleEdge(0, 0, 1 + k * gap));
    std::vector<MaterialFace> faces{{faceOf(wireOf({circles[0]}), {wireOf({spot})}), 1},
                                    {faceOf(wireOf({spot})), 2}};
    for (int k = 0; k < n; ++k)
        faces.push_back({faceOf(wireOf({circles[k + 1]}), {wireOf({circles[k]})}), k + 3});
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(faces, 0.1); }), PATIENCE);
    const std::map<int, double> area = areas(mesh);
    ASSERT_EQ(area.size(), std::size_t(n) + 2);
    for (int k = 0; k < n; ++k)
        EXPECT_NEAR(area.at(k + 3), 2 * PI * (1 + (k + 0.5) * gap) * gap, 0.3 * 2 * PI * gap);
}

TEST(FaceSpeed, EdgesThatOverlapALittle)
{
    // Disks in holes that they miss by 1e-5 at most, as if they had been made by another program.
    // It must not take long to see that they cannot be kept apart.
    const int n = 6, N = 24;
    const double toCircle = 3 / (2 + std::cos(2 * PI / N)); // so far out are the points of a spline
    std::vector<TopoDS_Wire> holes;
    std::vector<MaterialFace> faces;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const double x = 3 * i + 1.5, y = 3 * j + 1.5;
            std::vector<gp_Pnt> points;
            for (int k = 0; k < N; ++k) {
                const double a = 2 * PI * (k + 0.37) / N,
                             r = toCircle * (1 + 3e-7 * (2 * (k % 2) - 1));
                points.push_back({x + r * std::cos(a), y + r * std::sin(a), 0});
            }
            holes.push_back(wireOf({circleEdge(x, y, 1)}));
            faces.push_back({faceOf(wireOf({splineEdge(points)})), 2});
        }
    faces.push_back({faceOf(rectangleWire(0, 0, 3 * n, 3 * n), holes), 1});
    EXPECT_LT(secondsOf([&] {
                  expectError(ErrorCode::Crossing, "crosses or covers",
                              [&] { triangulate(faces, 0.1); });
              }),
              PATIENCE);
}

} // namespace
