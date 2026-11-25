// Algorithmic Heights - Merge Sort
// https://rosalind.info/problems/ms/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    tasks::printRange(out, ms(readList<int>(in, count)));
}

} // namespace

REGISTER_TASK("ms", "Merge Sort", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_ms.txt", run);
