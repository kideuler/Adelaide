// Writes triangle meshes to a Wavefront OBJ file, which most viewers can open.
#pragma once

#include <adelaide/adelaide.hpp>

#include <fstream>
#include <string>

class ObjFile {
public:
    explicit ObjFile(const std::string& name) : file_(name) { file_.precision(12); }

    void add(const adelaide::TriMesh& mesh)
    {
        for (const auto& p : mesh.points) file_ << "v " << p.x << ' ' << p.y << ' ' << p.z << '\n';
        for (const auto& t : mesh.triangles)
            file_ << "f " << first_ + t[0] << ' ' << first_ + t[1] << ' ' << first_ + t[2] << '\n';
        first_ += mesh.points.size();
    }

private:
    std::ofstream file_;
    std::size_t first_ = 1; // OBJ counts from 1
};
