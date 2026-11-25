// Algorithmic Heights - Bellman-Ford Algorithm
// https://rosalind.info/problems/bf/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = directedAdjList(in, nodeNumber);
    const auto distances = bf(adjList, nodeNumber);
    for (int node = 1; node <= nodeNumber; ++node)
    {
        if (node > 1) out << " ";
        if (distances[node] == INT_MAX) out << "x";
        else out << distances[node];
    }
    out << "\n";
}

} // namespace

REGISTER_TASK("bf", "Bellman-Ford Algorithm", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_bf.txt", run);
