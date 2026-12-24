// Meshes all planar faces of a CAD shape: of a BREP file, or of a block with a hole through it.
//   faces [h] [file.brep]
#include "obj.hpp"

#include <adelaide/occt.hpp>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>

#include <iostream>

int main(int argc, char** argv)
try {
    const double h = argc > 1 ? std::stod(argv[1]) : 1;
    TopoDS_Shape shape;
    if (argc > 2) {
        if (!BRepTools::Read(shape, argv[2], BRep_Builder()))
            throw std::runtime_error(std::string("cannot read ") + argv[2]);
    } else {
        const gp_Ax2 axis(gp_Pnt(6, 5, 0), gp_Dir(0, 0, 1));
        shape = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(20., 10., 4.).Shape(),
                                BRepPrimAPI_MakeCylinder(axis, 3., 4.).Shape());
    }

    ObjFile file("faces.obj");
    for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next()) {
        try {
            const adelaide::TriMesh mesh = adelaide::triangulate(TopoDS::Face(it.Current()), h);
            file.add(mesh);
            std::cout << mesh.triangles.size() << " triangles\n";
        } catch (const adelaide::Error& e) {
            if (e.code() != adelaide::ErrorCode::NotPlanar) throw;
            std::cout << "skipped: " << e.what() << '\n';
        }
    }
    std::cout << "written to faces.obj\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
