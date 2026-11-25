// Bioinformatics Stronghold - Partial Permutations
// https://rosalind.info/problems/pper/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int n = 0, k = 0;
    in >> n >> k;
    // NOTE: this throws for the supplied input. BigInteger multiplication does
    // not yet handle operands of very different lengths - see the comments on
    // numberOfPartialPermutations() and BigInteger::longMultiplication().
    out << numberOfPartialPermutations(n, k) << "\n";
}

} // namespace

REGISTER_TASK("pper", "Partial Permutations", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_pper.txt", run);
