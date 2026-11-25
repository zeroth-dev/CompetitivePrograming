// Bioinformatics Stronghold - Enumerating Gene Orders
// https://rosalind.info/problems/perm/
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
    const auto permutations = allPermutations(n);
    out << permutations.size() << "\n";
    for (const auto& permutation : permutations)
    {
        tasks::printRange(out, permutation);
    }
}

} // namespace

REGISTER_TASK("perm", "Enumerating Gene Orders", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_perm.txt", run);
