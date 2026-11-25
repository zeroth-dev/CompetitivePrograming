// Algorithmic Heights - Binary Search
// https://rosalind.info/problems/bins/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int arraySize = 0, queryCount = 0;
    in >> arraySize >> queryCount;
    const auto sorted = readList<int>(in, arraySize);
    const auto queries = readList<int>(in, queryCount);
    tasks::printRange(out, bins(sorted, queries));
}

} // namespace

REGISTER_TASK("bins", "Binary Search", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_bins.txt", run);
