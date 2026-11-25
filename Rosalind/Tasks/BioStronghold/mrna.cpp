// Bioinformatics Stronghold - Inferring mRNA from Protein
// https://rosalind.info/problems/mrna/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    out << RNACombinations(readSequence(in)) << "\n";
}

} // namespace

REGISTER_TASK("mrna", "Inferring mRNA from Protein", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_mrna.txt", run);
