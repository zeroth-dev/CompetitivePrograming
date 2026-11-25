// Bioinformatics Stronghold - Translating RNA into Protein
// https://rosalind.info/problems/prot/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    out << RNA2prot(readSequence(in)) << "\n";
}

} // namespace

REGISTER_TASK("prot", "Translating RNA into Protein", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_prot.txt", run);
