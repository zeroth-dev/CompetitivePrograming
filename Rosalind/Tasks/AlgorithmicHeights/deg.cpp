// Algorithmic Heights - Degree Array
// https://rosalind.info/problems/deg/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    const auto adjMatrix = undirectedAdjMatrix(in, nodeNumber);
    // NOTE: deg() skips nodes whose degree is zero, so an input containing an
    // isolated node produces fewer numbers than the problem asks for.
    tasks::printRange(out, deg(adjMatrix));
}

} // namespace

REGISTER_TASK("deg", "Degree Array", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_deg.txt", run);
