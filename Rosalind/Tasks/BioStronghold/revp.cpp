// Bioinformatics Stronghold - Locating Restriction Sites
// https://rosalind.info/problems/revp/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    tasks::printPairs(out, findReversePalin(fasta.second.front()));
}

} // namespace

REGISTER_TASK("revp", "Locating Restriction Sites", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_revp.txt", run);
