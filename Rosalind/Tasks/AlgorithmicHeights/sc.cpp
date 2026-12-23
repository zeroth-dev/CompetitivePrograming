// Algorithmic Heights - Semi-Connected Graph
// https://rosalind.info/problems/sc/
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
            out << sc(adjList, nodeNumber) << (i + 1 == graphCount ? "\n" : " ");
        }
    }

} // namespace

REGISTER_TASK("sc", "Semi-Connected Graph", "Algorithmic Heights",
    "AlgorithmicHeights/rosalind_sc.txt", run);
