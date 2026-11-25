// Algorithmic Heights - Topological Sorting
// https://rosalind.info/problems/ts/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = directedAdjListUnity(in, nodeNumber);
    tasks::printRange(out, ts(adjList, nodeNumber));
}

} // namespace

REGISTER_TASK("ts", "Topological Sorting", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_ts.txt", run);
