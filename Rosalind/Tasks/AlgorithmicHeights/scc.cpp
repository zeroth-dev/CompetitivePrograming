// Algorithmic Heights - Strongly Connected Components
// https://rosalind.info/problems/scc/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

    void run(std::istream& in, std::ostream& out)
    {
        int nodeNumber = 0;
        const auto adjList = directedAdjListUnity(in, nodeNumber);
        out << scc(adjList, nodeNumber);
    }

} // namespace

REGISTER_TASK("scc", "Strongly Connected Components", "Algorithmic Heights",
    "AlgorithmicHeights/rosalind_scc.txt", run);
