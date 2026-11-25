// Algorithmic Heights - 3SUM
// https://rosalind.info/problems/3sum/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    for (const auto& dataset : readDatasets(in))
    {
        tasks::printRange(out, sum3(dataset));
    }
}

} // namespace

REGISTER_TASK("3sum", "3SUM", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_3sum.txt", run);
