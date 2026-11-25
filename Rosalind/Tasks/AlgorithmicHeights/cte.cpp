// Algorithmic Heights - Shortest Cycle Through a Given Edge
// https://rosalind.info/problems/cte/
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
        int nodeNumber = 0, edgeCount = 0;
        in >> nodeNumber >> edgeCount;

        std::multimap<int, std::pair<int, int>> adjList;
        int targetFrom = 0, targetTo = 0;
        for (int edge = 0; edge < edgeCount; ++edge)
        {
            int from = 0, to = 0, weight = 0;
            in >> from >> to >> weight;
            // The first edge of each graph is the one the cycle has to use.
            if (edge == 0) { targetFrom = from; targetTo = to; }
            adjList.insert({ from, { to, weight } });
        }
        out << cte(adjList, nodeNumber, targetFrom, targetTo)
            << (i + 1 == graphCount ? "\n" : " ");
    }
}

} // namespace

REGISTER_TASK("cte", "Shortest Cycle Through a Given Edge", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_cte.txt", run);
