// Algorithmic Heights - Double-Degree Array
// https://rosalind.info/problems/ddeg/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = undirectedAdjList(in, nodeNumber);
    const auto doubleDegrees = ddeg(adjList);
    for (int node = 1; node <= nodeNumber; ++node)
    {
        if (node > 1) out << " ";
        out << (node < static_cast<int>(doubleDegrees.size()) ? doubleDegrees[node] : 0);
    }
    out << "\n";
}

} // namespace

REGISTER_TASK("ddeg", "Double-Degree Array", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_ddeg.txt", run);
