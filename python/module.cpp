// The Python module `adelaide`. It needs nothing but the C API of Python.
//
// Names and meanings are those of adelaide.hpp and occt.hpp. A mesh stays in C++, and Python looks
// at it through the buffer protocol, which NumPy understands: nothing is copied. Nobody can change
// a mesh either, so several threads can use the same one.
#include <Python.h>

#include <adelaide/adelaide.hpp>

#include <exception>
#include <memory>
#include <new>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef ADELAIDE_WITH_OCCT
#include <adelaide/occt.hpp>

#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>

#include <sstream>
#endif

namespace {

using namespace adelaide;

// ---- Errors ----

/// Python has an exception to raise as soon as the C++ functions have returned.
struct Raised {};

struct Release {
    void operator()(PyObject* object) const { Py_DECREF(object); }
};
using Object = std::unique_ptr<PyObject, Release>;

/// What a function of the C API returned, unless it raised something.
Object check(PyObject* result)
{
    if (!result) throw Raised();
    return Object(result);
}

void check(int result)
{
    if (result < 0) throw Raised();
}

/// Format and arguments are those of PyErr_Format.
template <class... Arguments>
[[noreturn]] void fail(PyObject* exception, const char* format, Arguments... arguments)
{
    PyErr_Format(exception, format, arguments...);
    throw Raised();
}

/// Says in other words what a TypeError is about.
[[noreturn]] void explain(const std::string& message)
{
    if (PyErr_ExceptionMatches(PyExc_TypeError)) PyErr_SetString(PyExc_TypeError, message.c_str());
    throw Raised();
}

PyObject* errorType = nullptr; // adelaide.Error

const char* nameOf(ErrorCode code)
{
    switch (code) {
    case ErrorCode::InvalidInput: return "InvalidInput";
    case ErrorCode::OpenBoundary: return "OpenBoundary";
    case ErrorCode::NotPlanar: return "NotPlanar";
    case ErrorCode::Crossing: return "Crossing";
    case ErrorCode::WrongLoops: return "WrongLoops";
    case ErrorCode::SamplingFailed: return "SamplingFailed";
    case ErrorCode::WrongMaterials: return "WrongMaterials";
    }
    return "";
}

[[noreturn]] void raise(const Error& e)
{
    const Object error = check(PyObject_CallFunction(errorType, "s", e.what()));
    const Object code = check(PyUnicode_FromString(nameOf(e.code())));
    const Object edges = check(PyList_New(0));
    for (const int edge : e.edges())
        check(PyList_Append(edges.get(), check(PyLong_FromLong(edge)).get()));
    check(PyObject_SetAttrString(error.get(), "code", code.get()));
    check(PyObject_SetAttrString(error.get(), "edges", edges.get()));
    PyErr_SetObject(errorType, error.get());
    throw Raised();
}

/// Runs what a function of the module does, and turns the exceptions of C++ into those of Python.
template <class Run>
PyObject* guarded(const Run& run)
{
    try {
        try {
            return run();
        } catch (const Error& e) {
            raise(e);
        }
    } catch (const Raised&) {
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
    } catch (const std::exception& e) {
        PyErr_SetString(PyExc_RuntimeError, e.what());
    }
    return nullptr;
}

// ---- Objects ----

/// A value of C++ as an object of Python.
template <class T>
struct Box {
    PyObject head;
    T value;
};

/// The type of Box<T> in Python. For Point3 and Segment it is that of a tuple with names instead.
template <class T>
PyTypeObject* typeOf = nullptr;

template <class T>
bool is(PyObject* object)
{
    return PyObject_TypeCheck(object, typeOf<T>);
}

template <class T>
T& valueOf(PyObject* object)
{
    return reinterpret_cast<Box<T>*>(object)->value;
}

template <class T>
PyObject* box(T value)
{
    Object object = check(typeOf<T>->tp_alloc(typeOf<T>, 0));
    new (&valueOf<T>(object.get())) T(std::move(value));
    return object.release();
}

template <class T>
void destroy(PyObject* object)
{
    PyTypeObject* type = Py_TYPE(object);
    valueOf<T>(object).~T();
    type->tp_free(object);
    Py_DECREF(type);
}

/// For types that only the functions of the module make.
PyObject* refuse(PyTypeObject* type, PyObject*, PyObject*)
{
    PyErr_Format(PyExc_TypeError, "cannot create '%s' instances", type->tp_name);
    return nullptr;
}

// ---- What Python gets to see ----

/// Rows of numbers in a vector of C++.
struct Array {
    Object owner; ///< of the vector
    const char* data;
    const char* format;    ///< of a number, as in the module `struct` of Python: "d" or "i"
    PyTypeObject* row;     ///< a tuple with names, or null if it has none
    Py_ssize_t shape[2];   ///< rows, and numbers in each
    Py_ssize_t strides[2]; ///< in bytes
};

template <class Row>
PyObject* show(PyObject* owner, const std::vector<Row>& rows)
{
    using Number =
        std::conditional_t<std::is_same_v<Row, double> || std::is_same_v<Row, Point3>, double, int>;
    constexpr Py_ssize_t row = sizeof(Row), number = sizeof(Number);
    Py_INCREF(owner);
    return box(Array{Object(owner),
                     reinterpret_cast<const char*>(rows.data()),
                     std::is_same_v<Number, double> ? "d" : "i",
                     typeOf<Row>,
                     {Py_ssize_t(rows.size()), row / number},
                     {row, number}});
}

/// Shows a member of a mesh.
template <class T, auto member>
PyObject* get(PyObject* self, void*)
{
    return guarded([&] { return show(self, valueOf<T>(self).*member); });
}

Py_ssize_t lengthOf(PyObject* self) { return valueOf<Array>(self).shape[0]; }

PyObject* rowOf(PyObject* self, Py_ssize_t k)
{
    const Array& array = valueOf<Array>(self);
    return guarded([&] {
        if (k < 0 || k >= array.shape[0]) fail(PyExc_IndexError, "index out of range");
        const auto number = [&](Py_ssize_t i) {
            const char* at = array.data + k * array.strides[0] + i * array.strides[1];
            return check(*array.format == 'd'
                             ? PyFloat_FromDouble(*reinterpret_cast<const double*>(at))
                             : PyLong_FromLong(*reinterpret_cast<const int*>(at)));
        };
        const Py_ssize_t n = array.shape[1];
        if (n == 1) return number(0).release();
        Object row = check(array.row ? PyStructSequence_New(array.row) : PyTuple_New(n));
        for (Py_ssize_t i = 0; i < n; ++i) PyTuple_SET_ITEM(row.get(), i, number(i).release());
        return row.release();
    });
}

/// What is in [...]: the number of a row, or a slice.
PyObject* pick(PyObject* self, PyObject* key)
{
    if (!PyIndex_Check(key)) {
        const Object rows(PySequence_List(self));
        return rows ? PyObject_GetItem(rows.get(), key) : nullptr;
    }
    const Py_ssize_t k = PyNumber_AsSsize_t(key, PyExc_IndexError);
    if (k == -1 && PyErr_Occurred()) return nullptr;
    return rowOf(self, k < 0 ? k + lengthOf(self) : k);
}

PyObject* describe(PyObject* self)
{
    const Array& array = valueOf<Array>(self);
    const char* number = *array.format == 'd' ? "float" : "int";
    if (array.shape[1] == 1)
        return PyUnicode_FromFormat("<adelaide.Array of %zd %s>", array.shape[0], number);
    return PyUnicode_FromFormat("<adelaide.Array of %zd x %zd %s>", array.shape[0], array.shape[1],
                                number);
}

int lend(PyObject* self, Py_buffer* view, int flags)
{
    Array& array = valueOf<Array>(self);
    const int dimensions = array.shape[1] == 1 ? 1 : 2;
    const auto wants = [flags](int flag) { return (flags & flag) == flag; };
    view->obj = nullptr;
    if (wants(PyBUF_WRITABLE) || (dimensions == 2 && wants(PyBUF_F_CONTIGUOUS))) {
        PyErr_SetString(PyExc_BufferError, "a mesh is read-only and has its numbers row by row");
        return -1;
    }
    Py_INCREF(self);
    view->obj = self;
    view->buf = const_cast<char*>(array.data);
    view->len = array.shape[0] * array.strides[0];
    view->itemsize = array.strides[1];
    view->readonly = 1;
    view->ndim = dimensions;
    view->format = wants(PyBUF_FORMAT) ? const_cast<char*>(array.format) : nullptr;
    view->shape = wants(PyBUF_ND) ? array.shape : nullptr;
    view->strides = wants(PyBUF_STRIDES) ? array.strides : nullptr;
    view->suboffsets = nullptr;
    view->internal = nullptr;
    return 0;
}

// ---- What Python gives ----

/// Reads the arguments of a function, see PyArg_ParseTupleAndKeywords.
template <class... Targets>
void parse(PyObject* arguments, PyObject* named, const char* format, std::vector<const char*> names,
           Targets... targets)
{
    names.push_back(nullptr);
    if (!PyArg_ParseTupleAndKeywords(arguments, named, format, const_cast<char**>(names.data()),
                                     targets...))
        throw Raised();
}

/// Calls read(element, name of the element) for a list, an array, or whatever has elements.
template <class Read>
void forEach(PyObject* object, const std::string& name, const char* kind, const Read& read)
{
    Object list;
    if (PyObject_CheckBuffer(object)) { // an array: faster than to ask it for one number at a time
        const Object view(PyMemoryView_FromObject(object));
        if (view) list.reset(PyObject_CallMethod(view.get(), "tolist", nullptr));
        if (!list) PyErr_Clear(); // it has numbers of a kind that only NumPy knows
    }
    const Object iterator(PyObject_GetIter(list ? list.get() : object));
    if (!iterator) explain(name + " must be " + kind);
    for (Py_ssize_t k = 0;; ++k) {
        const Object element(PyIter_Next(iterator.get()));
        if (!element) break;
        read(element.get(), name + "[" + std::to_string(k) + "]");
    }
    if (PyErr_Occurred()) throw Raised();
}

Point3 pointFrom(PyObject* object, const std::string& name)
{
    Point3 p;
    const Object row(PySequence_Tuple(object));
    if (!row || !PyArg_ParseTuple(row.get(), "dd|d", &p.x, &p.y, &p.z))
        explain(name + " must be (x, y) or (x, y, z)");
    return p;
}

Segment segmentFrom(PyObject* object, const std::string& name)
{
    Segment s;
    const Object row(PySequence_Tuple(object));
    if (!row ||
        !PyArg_ParseTuple(row.get(), "ii|iiii", &s.a, &s.b, &s.edge, &s.w, &s.matLeft, &s.matRight))
        explain(name + " must have two to six integers: (a, b, edge, w, matLeft, matRight)");
    return s;
}

double numberFrom(PyObject* object, const std::string& rule)
{
    const double number = PyFloat_AsDouble(object);
    if (number == -1 && PyErr_Occurred()) explain(rule + ", not " + Py_TYPE(object)->tp_name);
    return number;
}

/// With how many arguments to call a function: as many as have no default.
int countArguments(PyObject* function)
{
    const Object inspect = check(PyImport_ImportModule("inspect"));
    const Object signature(PyObject_CallMethod(inspect.get(), "signature", "(O)", function));
    if (!signature) { // some functions that are written in C do not tell
        if (!PyErr_ExceptionMatches(PyExc_ValueError)) throw Raised();
        PyErr_Clear();
        return 2;
    }
    const Object parameters = check(PyObject_GetAttrString(signature.get(), "parameters"));
    const Object list = check(PyMapping_Values(parameters.get()));
    int count = 0;
    bool takesAny = false;
    for (Py_ssize_t k = 0; k < PyList_GET_SIZE(list.get()); ++k) {
        PyObject* parameter = PyList_GET_ITEM(list.get(), k);
        const Object kind = check(PyObject_GetAttrString(parameter, "kind")),
                     value = check(PyObject_GetAttrString(parameter, "default")),
                     empty = check(PyObject_GetAttrString(parameter, "empty"));
        const long number = PyLong_AsLong(kind.get());
        count += number < 2 && value == empty; // 0: before a /, 1: usual
        takesAny = takesAny || number == 2;    // 2: *arguments
    }
    return count == 0 && takesAny ? 2 : count;
}

/// A function of Python as h.
class Function {
public:
    explicit Function(PyObject* function)
        : function_(function), arguments_(countArguments(function))
    {
        if (arguments_ < 1 || arguments_ > 3)
            fail(PyExc_TypeError,
                 "h must take x and y, or x, y and z, or a point p with p.x, p.y and p.z");
    }

    double operator()(Point3 p) const
    {
        const Object x = check(PyFloat_FromDouble(p.x)), y = check(PyFloat_FromDouble(p.y)),
                     z = check(PyFloat_FromDouble(p.z));
        PyObject* place[] = {x.get(), y.get(), z.get()};
        Object point;
        if (arguments_ == 1) {
            point = check(PyStructSequence_New(typeOf<Point3>));
            for (int i = 0; i < 3; ++i) {
                Py_INCREF(place[i]);
                PyTuple_SET_ITEM(point.get(), i, place[i]);
            }
            place[0] = point.get();
        }
        const Object h = check(PyObject_Vectorcall(function_, place, arguments_, nullptr));
        return numberFrom(h.get(), "h must return a number");
    }

private:
    PyObject* function_; // the caller has a reference
    int arguments_;
};

struct Size {
    SizeField h;
    bool usesPython;
};

Size sizeFrom(PyObject* h, double maxGrowth)
{
    const auto size = [=](SizeField field, bool usesPython = false) {
        field.maxGrowth = maxGrowth;
        return Size{field, usesPython};
    };
    if (is<Interpolation>(h)) return size(valueOf<Interpolation>(h));
    if (PyCallable_Check(h)) return size(Function(h), true);
    return size(numberFrom(h, "h must be a number or a function"));
}

/// The result of run(). If that does not use Python, other threads can go on in the meantime.
template <class Run>
auto compute(bool usesPython, const Run& run)
{
    if (usesPython) return run();
    std::optional<decltype(run())> result;
    std::exception_ptr exception;
    PyThreadState* const thread = PyEval_SaveThread();
    try {
        result.emplace(run());
    } catch (...) {
        exception = std::current_exception();
    }
    PyEval_RestoreThread(thread);
    if (exception) std::rethrow_exception(exception);
    return std::move(*result);
}

const double MAX_GROWTH = SizeField(1).maxGrowth;

// ---- Functions ----

PyObject* newMesh1D(PyTypeObject*, PyObject* arguments, PyObject* named)
{
    return guarded([&] {
        PyObject *points, *segments;
        parse(arguments, named, "OO:Mesh1D", {"points", "segments"}, &points, &segments);
        const char kind[] = "a list or an array";
        Mesh1D mesh;
        forEach(points, "points", kind, [&](PyObject* point, const std::string& name) {
            mesh.points.push_back(pointFrom(point, name));
        });
        forEach(segments, "segments", kind, [&](PyObject* segment, const std::string& name) {
            mesh.segments.push_back(segmentFrom(segment, name));
        });
        return box(std::move(mesh));
    });
}

PyObject* splitLongSegments(PyObject*, PyObject* arguments, PyObject* named)
{
    return guarded([&] {
        PyObject *boundary, *h;
        double maxGrowth = MAX_GROWTH;
        parse(arguments, named, "O!O|$d:splitLongSegments", {"boundary", "h", "maxGrowth"},
              typeOf<Mesh1D>, &boundary, &h, &maxGrowth);
        const Size size = sizeFrom(h, maxGrowth);
        return box(compute(size.usesPython, [&] {
            return adelaide::splitLongSegments(valueOf<Mesh1D>(boundary), size.h);
        }));
    });
}

#ifdef ADELAIDE_WITH_OCCT
/// A Face, or a list of (Face, matID).
std::vector<MaterialFace> facesFrom(PyObject* object, const std::string& name, const char* kind)
{
    if (is<TopoDS_Face>(object)) return {{valueOf<TopoDS_Face>(object), 0}};
    std::vector<MaterialFace> faces;
    forEach(object, name, kind, [&](PyObject* element, const std::string& elementName) {
        if (is<TopoDS_Face>(element)) { // it can do without a matID
            faces.push_back({valueOf<TopoDS_Face>(element), 0});
            return;
        }
        PyObject* face;
        int matID;
        const Object pair(PySequence_Tuple(element));
        if (!pair || !PyArg_ParseTuple(pair.get(), "O!i", typeOf<TopoDS_Face>, &face, &matID))
            explain(elementName + " must be (Face, matID)");
        faces.push_back({valueOf<TopoDS_Face>(face), matID});
    });
    return faces;
}

PyObject* readFaces(PyObject*, PyObject* file)
{
    return guarded([&] {
        const Object pathlib = check(PyImport_ImportModule("pathlib")),
                     path = check(PyObject_CallMethod(pathlib.get(), "Path", "(O)", file)),
                     content = check(PyObject_CallMethod(path.get(), "read_bytes", nullptr));
        std::istringstream stream(
            std::string(PyBytes_AS_STRING(content.get()), PyBytes_GET_SIZE(content.get())));
        TopoDS_Shape shape;
        try {
            BRepTools::Read(shape, stream, BRep_Builder());
        } catch (const Standard_Failure&) {
            shape.Nullify();
        }
        if (shape.IsNull()) fail(PyExc_ValueError, "%S is not a BREP file of Open CASCADE", file);
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
        TopExp::MapShapes(shape, TopAbs_FACE, faces);
        Object list = check(PyList_New(0));
        for (int k = 1; k <= faces.Extent(); ++k)
            check(PyList_Append(list.get(), Object(box(TopoDS::Face(faces(k)))).get()));
        return list.release();
    });
}

PyObject* sampleFaces(PyObject*, PyObject* arguments, PyObject* named)
{
    return guarded([&] {
        PyObject *object, *h;
        double maxGrowth = MAX_GROWTH;
        parse(arguments, named, "OO|$d:sampleFaces", {"faces", "h", "maxGrowth"}, &object, &h,
              &maxGrowth);
        const auto faces = facesFrom(object, "faces", "a Face or a list of (Face, matID)");
        const Size size = sizeFrom(h, maxGrowth);
        return box(compute(size.usesPython, [&] { return adelaide::sampleFaces(faces, size.h); }));
    });
}
#endif

PyObject* triangulate(PyObject*, PyObject* arguments, PyObject* named)
{
    return guarded([&] {
        PyObject *domain, *h, *normal = Py_None;
        double maxGrowth = MAX_GROWTH;
        const char* interior = "Left";
        Options options;
        parse(arguments, named, "OO|$dsOidi:triangulate",
              {"domain", "h", "maxGrowth", "interior", "normal", "smoothingSweeps",
               "planeTolerance", "maxHalvings"},
              &domain, &h, &maxGrowth, &interior, &normal, &options.smoothingSweeps,
              &options.planeTolerance, &options.maxHalvings);
        if (interior == std::string("EvenOdd"))
            options.interior = Interior::EvenOdd;
        else if (interior != std::string("Left"))
            fail(PyExc_ValueError, "interior must be 'Left' or 'EvenOdd', not '%s'", interior);
        if (normal != Py_None) options.normal = pointFrom(normal, "normal");
        const Size size = sizeFrom(h, maxGrowth);
        if (is<Mesh1D>(domain))
            return box(compute(size.usesPython, [&] {
                return adelaide::triangulate(valueOf<Mesh1D>(domain), size.h, options);
            }));
#ifdef ADELAIDE_WITH_OCCT
        const auto faces =
            facesFrom(domain, "domain", "a Mesh1D, a Face, or a list of (Face, matID)");
        return box(compute(size.usesPython,
                           [&] { return adelaide::triangulate(faces, size.h, options); }));
#else
        fail(PyExc_TypeError, "domain must be a Mesh1D, not %s", Py_TYPE(domain)->tp_name);
#endif
    });
}

PyObject* interpolate(PyObject*, PyObject* arguments, PyObject* named)
{
    return guarded([&] {
        PyObject *mesh, *object;
        parse(arguments, named, "O!O:interpolate", {"mesh", "values"}, typeOf<TriMesh>, &mesh,
              &object);
        std::vector<double> values;
        forEach(object, "values", "a list or an array",
                [&](PyObject* value, const std::string& name) {
                    values.push_back(numberFrom(value, name + " must be a number"));
                });
        return box(
            compute(false, [&] { return adelaide::interpolate(valueOf<TriMesh>(mesh), values); }));
    });
}

/// The value of an interpolation at a place.
PyObject* evaluate(PyObject* self, PyObject* arguments, PyObject* named)
{
    return guarded([&] {
        Point3 p;
        parse(arguments, named, "dd|d", {"x", "y", "z"}, &p.x, &p.y, &p.z);
        return PyFloat_FromDouble(valueOf<Interpolation>(self)(p));
    });
}

// ---- The module ----

const char MODULE[] =
    R"(Adelaide: triangle meshes of planar domains, by an advancing-front Delaunay method.

    import adelaide
    import numpy as np

    h = lambda x, y: 0.01 + 0.2 * x
    boundary = adelaide.Mesh1D(points=[(0, 0), (2, 0), (2, 1), (0, 1)],
                               segments=[(0, 1), (1, 2), (2, 3), (3, 0)])
    mesh = adelaide.triangulate(adelaide.splitLongSegments(boundary, h), h)
    triangles = np.array(mesh.triangles)

h is the wanted length of the edges: a number, a function of the position, or what interpolate
returns. A function gets as many arguments as it needs: x and y, or x, y and z, or a point p with
p.x, p.y and p.z.

Names and meanings are the same as in C++, see adelaide.hpp.)";

const char MESH_1D[] = R"(Mesh1D(points, segments)
--

The boundary of a domain, and lines in it. Lists or arrays will do.

points: (x, y) or (x, y, z), all in one plane.
segments: (a, b), the indices of two points. The domain is on the left of a -> b. Up to four more
integers can follow: edge, w, matLeft and matRight. w is 1, or -1 if the domain is on the right, or
0 for a line inside the domain. The others are 0 where you do not give them: a number of yours for
the segment, and the materials on its left and on its right.)";

const char TRI_MESH[] = R"(A triangle mesh, made by triangulate.

Its arrays are read-only. numpy.array copies them, numpy.asarray does not. They also work like a
list, of numbers or of tuples.)";

const char ARRAY[] = "Numbers of a mesh, to be read by numpy.array, or like a list.";

const char INTERPOLATION[] = "A function of the position, made by interpolate: f(x, y, z=0).";

const char TRIANGULATE[] =
    R"(triangulate($module, domain, h, *, maxGrowth=1.3, interior='Left', normal=None, smoothingSweeps=3, planeTolerance=0.001, maxHalvings=20)
--

Fills a domain with triangles whose edges are about h long. Returns a TriMesh.

domain: a Mesh1D, a Face, or a list with (Face, matID) for each face.
h: a number, a function of the position, or what interpolate returns.
maxGrowth: how much longer than its neighbours an edge may be, about.
interior: 'EvenOdd' ignores the direction of the segments of a Mesh1D.
normal: (x, y, z), the side of the plane that the triangles of a Mesh1D are to face.
smoothingSweeps, planeTolerance, maxHalvings: see Options in adelaide.hpp.)";

const char SPLIT[] = R"(splitLongSegments($module, boundary, h, *, maxGrowth=1.3)
--

Cuts every segment that is longer than h into pieces of at most h. Returns a Mesh1D, in which the
old points keep their indices.)";

const char INTERPOLATE[] = R"(interpolate($module, mesh, values)
--

The function that has these values at the points of the mesh and is linear in its triangles. Use it
as h for the next mesh, or call it to carry your results over: f(x, y).)";

const char READ_FACES[] = R"(readFaces($module, path)
--

The faces in a BREP file of Open CASCADE, as a list of Face.)";

const char SAMPLE_FACES[] = R"(sampleFaces($module, faces, h, *, maxGrowth=1.3)
--

Turns the edges of a Face, or of a list with (Face, matID) for each face, into a Mesh1D whose
segments are at most h long.)";

const char ERROR[] = R"(Why there is no mesh.

code: one of 'InvalidInput', 'OpenBoundary', 'NotPlanar', 'Crossing', 'WrongLoops',
'SamplingFailed' and 'WrongMaterials'.
edges: the number `edge` of the segments that the message is about.)";

PyGetSetDef mesh1DArrays[] = {{"points", get<Mesh1D, &Mesh1D::points>, nullptr, "x, y, z", nullptr},
                              {"segments", get<Mesh1D, &Mesh1D::segments>, nullptr,
                               "a, b, edge, w, matLeft, matRight", nullptr},
                              {}};

PyGetSetDef triMeshArrays[] = {
    {"points", get<TriMesh, &TriMesh::points>, nullptr,
     "x, y, z: first the points of the 1D mesh in their old order, then the new ones", nullptr},
    {"triangles", get<TriMesh, &TriMesh::triangles>, nullptr,
     "Three indices of points for each, counter-clockwise about the normal", nullptr},
    {"matID", get<TriMesh, &TriMesh::matID>, nullptr,
     "The material of every triangle, 0 if none is given", nullptr},
    {"segments", get<TriMesh, &TriMesh::segments>, nullptr,
     "The 1D mesh in the triangle mesh: a, b, edge, w, matLeft, matRight", nullptr},
    {"source", get<TriMesh, &TriMesh::source>, nullptr,
     "For every point its index in the 1D mesh, or -1 if it is new", nullptr},
    {"h", get<TriMesh, &TriMesh::h>, nullptr,
     "The edge length that was wanted at every point. Change it and see interpolate", nullptr},
    {}};

PyCFunction withNames(PyCFunctionWithKeywords function)
{
    return reinterpret_cast<PyCFunction>(reinterpret_cast<void (*)()>(function));
}

PyMethodDef functions[] = {
    {"triangulate", withNames(triangulate), METH_VARARGS | METH_KEYWORDS, TRIANGULATE},
    {"splitLongSegments", withNames(splitLongSegments), METH_VARARGS | METH_KEYWORDS, SPLIT},
    {"interpolate", withNames(interpolate), METH_VARARGS | METH_KEYWORDS, INTERPOLATE},
#ifdef ADELAIDE_WITH_OCCT
    {"readFaces", readFaces, METH_O, READ_FACES},
    {"sampleFaces", withNames(sampleFaces), METH_VARARGS | METH_KEYWORDS, SAMPLE_FACES},
#endif
    {}};

template <class T>
void addType(PyObject* module, const char* name, const char* doc, std::vector<PyType_Slot> slots)
{
    const auto add = [&](int slot, const void* value) {
        slots.push_back({slot, const_cast<void*>(value)});
    };
    add(Py_tp_doc, doc);
    add(Py_tp_dealloc, reinterpret_cast<void*>(destroy<T>));
    add(0, nullptr);
    PyType_Spec spec{name, int(sizeof(Box<T>)), 0, Py_TPFLAGS_DEFAULT, slots.data()};
    typeOf<T> = reinterpret_cast<PyTypeObject*>(check(PyType_FromSpec(&spec)).release());
    check(PyModule_AddType(module, typeOf<T>));
}

/// A tuple whose elements have names.
template <class T>
void addRow(PyObject* module, const char* name, std::vector<const char*> elements)
{
    std::vector<PyStructSequence_Field> fields;
    for (const char* element : elements) fields.push_back({element, nullptr});
    fields.push_back({nullptr, nullptr});
    PyStructSequence_Desc description{name, nullptr, fields.data(), int(elements.size())};
    typeOf<T> = PyStructSequence_NewType(&description);
    if (!typeOf<T>) throw Raised();
    check(PyModule_AddType(module, typeOf<T>));
}

} // namespace

PyMODINIT_FUNC PyInit_adelaide()
{
    static PyModuleDef definition{PyModuleDef_HEAD_INIT,
                                  "adelaide",
                                  MODULE,
                                  -1,
                                  functions,
                                  nullptr,
                                  nullptr,
                                  nullptr,
                                  nullptr};
    return guarded([] {
        Object module = check(PyModule_Create(&definition));
        const auto slot = [](auto* value) { return reinterpret_cast<void*>(value); };
        const PyType_Slot noNew{Py_tp_new, slot(refuse)};
        addRow<Point3>(module.get(), "adelaide.Point3", {"x", "y", "z"});
        addRow<Segment>(module.get(), "adelaide.Segment",
                        {"a", "b", "edge", "w", "matLeft", "matRight"});
        addType<Array>(module.get(), "adelaide.Array", ARRAY,
                       {noNew,
                        {Py_sq_length, slot(lengthOf)},
                        {Py_sq_item, slot(rowOf)},
                        {Py_mp_subscript, slot(pick)},
                        {Py_tp_repr, slot(describe)},
                        {Py_bf_getbuffer, slot(lend)}});
        addType<Mesh1D>(module.get(), "adelaide.Mesh1D", MESH_1D,
                        {{Py_tp_new, slot(newMesh1D)}, {Py_tp_getset, mesh1DArrays}});
        addType<TriMesh>(module.get(), "adelaide.TriMesh", TRI_MESH,
                         {noNew, {Py_tp_getset, triMeshArrays}});
        addType<Interpolation>(module.get(), "adelaide.Interpolation", INTERPOLATION,
                               {noNew, {Py_tp_call, slot(evaluate)}});
#ifdef ADELAIDE_WITH_OCCT
        addType<TopoDS_Face>(module.get(), "adelaide.Face", "A CAD face, made by readFaces.",
                             {noNew});
#endif
        errorType =
            check(PyErr_NewExceptionWithDoc("adelaide.Error", ERROR, PyExc_ValueError, nullptr))
                .release();
        check(PyObject_SetAttrString(module.get(), "Error", errorType));
        check(PyModule_AddStringConstant(module.get(), "__version__", ADELAIDE_VERSION));
#ifdef Py_GIL_DISABLED
        PyUnstable_Module_SetGIL(module.get(), Py_MOD_GIL_NOT_USED);
#endif
        return module.release();
    });
}
