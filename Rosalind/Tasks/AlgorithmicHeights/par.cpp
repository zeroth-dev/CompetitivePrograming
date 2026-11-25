// Algorithmic Heights - 2-Way Partition
// https://rosalind.info/problems/par/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    auto values = readList<int>(in, count);
    par(values, 0, static_cast<int>(values.size()) - 1);
    tasks::printRange(out, values);
}

} // namespace

REGISTER_TASK("par", "2-Way Partition", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_par.txt", run);
