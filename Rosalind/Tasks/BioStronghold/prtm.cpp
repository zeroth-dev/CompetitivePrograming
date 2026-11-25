// Bioinformatics Stronghold - Calculating Protein Mass
// https://rosalind.info/problems/prtm/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    out << std::fixed << std::setprecision(3)
        << proteinMass(readSequence(in)) << "\n";
}

} // namespace

REGISTER_TASK("prtm", "Calculating Protein Mass", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_prtm.txt", run);
