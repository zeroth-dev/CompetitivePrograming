// Bioinformatics Stronghold - Independent Alleles
// https://rosalind.info/problems/lia/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int generations = 0, atLeast = 0;
    in >> generations >> atLeast;

    // Generation k has 2^k organisms, each AaBb with probability 1/4
    // independently, so the count is binomial.
    const int organisms = 1 << generations;
    double probability = 0.0;
    for (int matching = atLeast; matching <= organisms; ++matching)
    {
        probability += binomialProbability(organisms, matching, 0.25);
    }
    out << std::fixed << std::setprecision(3) << probability << "\n";
}

} // namespace

REGISTER_TASK("lia", "Independent Alleles", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_lia.txt", run);
