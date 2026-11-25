// Algorithmic Heights - Merge Two Sorted Arrays
// https://rosalind.info/problems/mer/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int firstSize = 0;
    in >> firstSize;
    const auto first = readList<int>(in, firstSize);
    int secondSize = 0;
    in >> secondSize;
    const auto second = readList<int>(in, secondSize);
    tasks::printRange(out, mer(first, second));
}

} // namespace

REGISTER_TASK("mer", "Merge Two Sorted Arrays", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_mer.txt", run);
