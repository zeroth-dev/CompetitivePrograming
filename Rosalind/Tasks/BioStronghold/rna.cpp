// Bioinformatics Stronghold - Transcribing DNA into RNA
// https://rosalind.info/problems/rna/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    out << DNA2RNA(readSequence(in)) << "\n";
}

} // namespace

REGISTER_TASK("rna", "Transcribing DNA into RNA", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_rna.txt", run);
