// Writes a mesh and its matID to a legacy VTK file, for example for ParaView.
#pragma once

#include <adelaide/adelaide.hpp>

#include <fstream>
#include <string>

inline void writeVtk(const std::string& name, const adelaide::TriMesh& mesh)
{
    const std::size_t n = mesh.triangles.size();
    std::ofstream file(name);
    file.precision(12);
    file << "# vtk DataFile Version 3.0\nAdelaide\nASCII\nDATASET UNSTRUCTURED_GRID\n";
    file << "POINTS " << mesh.points.size() << " double\n";
    for (const auto& p : mesh.points) file << p.x << ' ' << p.y << ' ' << p.z << '\n';
    file << "CELLS " << n << ' ' << 4 * n << '\n';
    for (const auto& t : mesh.triangles) file << "3 " << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';
    file << "CELL_TYPES " << n << '\n';
    for (std::size_t k = 0; k < n; ++k) file << "5\n";
    file << "CELL_DATA " << n << "\nSCALARS matID int 1\nLOOKUP_TABLE default\n";
    for (const int mat : mesh.matID) file << mat << '\n';
}
