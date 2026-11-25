// Algorithmic Heights - Shortest Paths in DAG
// https://rosalind.info/problems/sdag/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = directedAdjList(in, nodeNumber);
    const auto distances = sdag(adjList, nodeNumber);
    for (std::size_t node = 0; node < distances.size(); ++node)
    {
        if (node > 0) out << " ";
        if (distances[node] == INT_MAX) out << "x";
        else out << distances[node];
    }
    out << "\n";
}

} // namespace

REGISTER_TASK("sdag", "Shortest Paths in DAG", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_sdag.txt", run);
