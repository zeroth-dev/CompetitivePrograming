// Bioinformatics Stronghold - Complementing a Strand of DNA
// https://rosalind.info/problems/revc/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    out << reverseComplementDNA(readSequence(in)) << "\n";
}

} // namespace

REGISTER_TASK("revc", "Complementing a Strand of DNA", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_revc.txt", run);
