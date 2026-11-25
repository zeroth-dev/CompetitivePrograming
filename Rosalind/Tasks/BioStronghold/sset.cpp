// Bioinformatics Stronghold - Counting Subsets
// https://rosalind.info/problems/sset/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int n = 0;
    in >> n;
    out << countingSubsets(n, 1000000) << "\n";
}

} // namespace

REGISTER_TASK("sset", "Counting Subsets", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_sset.txt", run);
