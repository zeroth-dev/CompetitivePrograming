// Algorithmic Heights - Insertion Sort
// https://rosalind.info/problems/ins/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    out << ins(readList<int>(in, count)) << "\n";
}

} // namespace

REGISTER_TASK("ins", "Insertion Sort", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_ins.txt", run);
