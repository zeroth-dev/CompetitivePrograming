// Algorithmic Heights - Negative Weight Cycle
// https://rosalind.info/problems/nwc/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int graphCount = 0;
    in >> graphCount;
    for (int i = 0; i < graphCount; ++i)
    {
        int nodeNumber = 0;
        const auto adjList = directedAdjList(in, nodeNumber);
        out << nwc(adjList, nodeNumber) << (i + 1 == graphCount ? "\n" : " ");
    }
}

} // namespace

REGISTER_TASK("nwc", "Negative Weight Cycle", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_nwc.txt", run);
