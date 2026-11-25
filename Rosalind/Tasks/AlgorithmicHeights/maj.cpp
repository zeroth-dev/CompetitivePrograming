// Algorithmic Heights - Majority Element
// https://rosalind.info/problems/maj/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    tasks::printRange(out, maj(readDatasets(in)));
}

} // namespace

REGISTER_TASK("maj", "Majority Element", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_maj.txt", run);
