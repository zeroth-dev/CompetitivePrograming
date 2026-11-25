// Algorithmic Heights - 3-Way Partition
// https://rosalind.info/problems/par3/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    tasks::printRange(out, par3(readList<int>(in, count)));
}

} // namespace

REGISTER_TASK("par3", "3-Way Partition", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_par3.txt", run);
