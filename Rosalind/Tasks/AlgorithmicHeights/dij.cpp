// Algorithmic Heights - Dijkstra Shortest Paths
// https://rosalind.info/problems/dij/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = directedAdjList(in, nodeNumber);
    tasks::printRange(out, dij(adjList, nodeNumber, 1));
}

} // namespace

REGISTER_TASK("dij", "Dijkstra Shortest Paths", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_dij.txt", run);
