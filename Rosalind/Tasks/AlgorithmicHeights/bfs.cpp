// Algorithmic Heights - Breadth-First Search
// https://rosalind.info/problems/bfs/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = directedAdjListUnity(in, nodeNumber);
    const auto distances = bfs(adjList);
    // bfs() sizes its result from the highest node that has an outgoing edge,
    // so trailing sink nodes have to be reported as unreachable here.
    for (int node = 1; node <= nodeNumber; ++node)
    {
        if (node > 1) out << " ";
        out << (node < static_cast<int>(distances.size()) ? distances[node] : -1);
    }
    out << "\n";
}

} // namespace

REGISTER_TASK("bfs", "Breadth-First Search", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_bfs.txt", run);
