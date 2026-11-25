// Algorithmic Heights - 2SUM
// https://rosalind.info/problems/2sum/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    tasks::printPairs(out, sum2(readDatasets(in)));
}

} // namespace

REGISTER_TASK("2sum", "2SUM", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_2sum.txt", run);
