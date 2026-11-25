// Bioinformatics Stronghold - Mendels First Law
// https://rosalind.info/problems/iprb/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int homozygousDominant = 0, heterozygous = 0, homozygousRecessive = 0;
    in >> homozygousDominant >> heterozygous >> homozygousRecessive;
    out << std::fixed << std::setprecision(5)
        << dominantProb(homozygousRecessive, heterozygous, homozygousDominant) << "\n";
}

} // namespace

REGISTER_TASK("iprb", "Mendels First Law", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_iprb.txt", run);
