// Writes a mesh and its matID to a legacy VTK file, for example for ParaView.
#pragma once

#include <adelaide/adelaide.hpp>

#include <array>
#include <fstream>
#include <string>
#include <vector>

/// N is 3 for triangles and 4 for tetrahedra.
template <std::size_t N>
void writeVtk(const std::string& name, const std::vector<adelaide::Point3>& points,
              const std::vector<std::array<int, N>>& cells, const std::vector<int>& matID)
{
    std::ofstream file(name);
    file.precision(12);
    file << "# vtk DataFile Version 3.0\nAdelaide\nASCII\nDATASET UNSTRUCTURED_GRID\n";
    file << "POINTS " << points.size() << " double\n";
    for (const auto& p : points) file << p.x << ' ' << p.y << ' ' << p.z << '\n';
    file << "CELLS " << cells.size() << ' ' << (N + 1) * cells.size() << '\n';
    for (const auto& cell : cells) {
        file << N;
        for (const int v : cell) file << ' ' << v;
        file << '\n';
    }
    file << "CELL_TYPES " << cells.size() << '\n';
    for (std::size_t k = 0; k < cells.size(); ++k) file << (N == 3 ? "5\n" : "10\n");
    file << "CELL_DATA " << cells.size() << "\nSCALARS matID int 1\nLOOKUP_TABLE default\n";
    for (const int mat : matID) file << mat << '\n';
}

inline void writeVtk(const std::string& name, const adelaide::TriMesh& mesh)
{
    writeVtk(name, mesh.points, mesh.triangles, mesh.matID);
}

inline void writeVtk(const std::string& name, const adelaide::TetMesh& mesh)
{
    writeVtk(name, mesh.points, mesh.tets, mesh.matID);
}
