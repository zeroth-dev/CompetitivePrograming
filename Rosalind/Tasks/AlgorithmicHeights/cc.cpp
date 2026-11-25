// Algorithmic Heights - Connected Components
// https://rosalind.info/problems/cc/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjList = undirectedAdjList(in, nodeNumber);
    out << cc(adjList, nodeNumber) << "\n";
}

} // namespace

REGISTER_TASK("cc", "Connected Components", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_cc.txt", run);
