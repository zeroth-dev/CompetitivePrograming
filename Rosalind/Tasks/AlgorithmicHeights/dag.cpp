// Algorithmic Heights - Testing Acyclicity
// https://rosalind.info/problems/dag/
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
        const auto adjList = directedAdjListUnity(in, nodeNumber);
        out << dag(adjList, nodeNumber) << (i + 1 == graphCount ? "\n" : " ");
    }
}

} // namespace

REGISTER_TASK("dag", "Testing Acyclicity", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_dag.txt", run);
