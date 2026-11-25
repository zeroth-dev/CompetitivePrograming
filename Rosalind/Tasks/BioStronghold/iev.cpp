// Bioinformatics Stronghold - Calculating Expected Offspring
// https://rosalind.info/problems/iev/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    // Six couple types, in the order the problem lists them. The numbers are
    // how many dominant-phenotype offspring each couple is expected to have.
    const double dominantPerCouple[6] = { 2.0, 2.0, 2.0, 1.5, 1.0, 0.0 };
    double expected = 0.0;
    for (int type = 0; type < 6; ++type)
    {
        double couples = 0.0;
        in >> couples;
        expected += couples * dominantPerCouple[type];
    }
    out << std::fixed << std::setprecision(1) << expected << "\n";
}

} // namespace

REGISTER_TASK("iev", "Calculating Expected Offspring", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_iev.txt", run);
