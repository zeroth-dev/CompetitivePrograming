// Algorithmic Heights - Counting Inversions
// https://rosalind.info/problems/inv/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    out << inv(readList<int>(in, count)) << "\n";
}

} // namespace

REGISTER_TASK("inv", "Counting Inversions", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_inv.txt", run);
