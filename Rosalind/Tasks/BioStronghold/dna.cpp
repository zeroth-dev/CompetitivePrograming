// Bioinformatics Stronghold - Counting DNA Nucleotides
// https://rosalind.info/problems/dna/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    tasks::printRange(out, countChars(readSequence(in)));
}

} // namespace

REGISTER_TASK("dna", "Counting DNA Nucleotides", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_dna.txt", run);
