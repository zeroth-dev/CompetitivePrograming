// Algorithmic Heights - Building a Heap
// https://rosalind.info/problems/hea/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    tasks::printRange(out, hea(readList<int>(in, count)));
}

} // namespace

REGISTER_TASK("hea", "Building a Heap", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_hea.txt", run);
