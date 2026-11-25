// Bioinformatics Stronghold - RNA Splicing
// https://rosalind.info/problems/splc/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    // First record is the coding DNA, the rest are the introns to remove.
    out << splicedProtein(fasta.second) << "\n";
}

} // namespace

REGISTER_TASK("splc", "RNA Splicing", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_splc.txt", run);
