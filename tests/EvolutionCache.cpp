// Build with an installed RGESolver. Run in an empty directory.
// c++ -std=c++17 tests/EvolutionCache.cpp $(rgesolver-config --cflags --libs) -o test-cache
// exe=$PWD/test-cache && dir=$(mktemp -d) && (cd "$dir" && "$exe") && rmdir "$dir"
#include "RGESolver.h"
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
const std::string prefix = "evolution_matrix_1000.000000_80.385000_";

// Give each archive a distinct CG -> CG entry to identify which matrix was used.
void writeMatrix(const std::string& tag, double marker)
{
    std::vector<double> matrix(NX * (NX - 59), 0.);
    matrix[idx(59, 59)] = marker;
    std::ofstream file(prefix + tag + ".dat", std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    boost::archive::binary_oarchive archive(file);
    archive << matrix;
}

void check(RGESolver& solver, double expected)
{
    solver.SetCoefficient("CG", 1.);
    solver.EvolveSMEFTOnly(1000., 80.385);
    const double result = solver.GetCoefficient("CG");
    if (result != expected)
        throw std::runtime_error("Expected CG = " + std::to_string(expected)
                                 + ", got " + std::to_string(result));
}

void testCache()
{
    writeMatrix("MFP", 1.);
    writeMatrix("MFP_v2", 2.);
    writeMatrix("UP", 3.);
    writeMatrix("DOWN", 4.);

    RGESolver solver;
    solver.GenerateSMInitialConditions(1000., "MFP", "Numeric");
    check(solver, 2.);

    // HEPfit resets and reinitializes the same solver at each point.
    // Replace the file to distinguish an in-memory hit from a second read.
    writeMatrix("MFP_v2", 5.);
    solver.Reset();
    solver.GenerateSMInitialConditions(1000., "MFP", "Numeric");
    check(solver, 2.);

    solver.Reset();
    check(solver, 3.);
    solver.GenerateSMInitialConditions(1000., "DOWN", "Numeric");
    check(solver, 4.);
    solver.GenerateSMInitialConditions(1000., "MFP", "Numeric");
    check(solver, 5.);
}
}

int main()
{
    if (!std::filesystem::is_empty(".")) {
        std::cerr << "Run the cache test in an empty directory.\n";
        return 1;
    }
    int status = 0;
    try {
        testCache();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        status = 1;
    }
    for (const auto& tag : {"MFP", "MFP_v2", "UP", "DOWN"})
        std::filesystem::remove(prefix + tag + ".dat");
    return status;
}
