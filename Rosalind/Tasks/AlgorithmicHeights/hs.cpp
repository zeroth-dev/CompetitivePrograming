// Algorithmic Heights - Heap Sort
// https://rosalind.info/problems/hs/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    tasks::printRange(out, hs(readList<int>(in, count)));
}

} // namespace

REGISTER_TASK("hs", "Heap Sort", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_hs.txt", run);
