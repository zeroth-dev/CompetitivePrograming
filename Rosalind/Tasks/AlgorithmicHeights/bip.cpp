// Algorithmic Heights - Testing Bipartiteness
// https://rosalind.info/problems/bip/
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
        const auto adjList = undirectedAdjList(in, nodeNumber);
        out << bip(adjList, nodeNumber) << (i + 1 == graphCount ? "\n" : " ");
    }
}

} // namespace

REGISTER_TASK("bip", "Testing Bipartiteness", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_bip.txt", run);
