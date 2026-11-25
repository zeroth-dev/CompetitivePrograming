// Bioinformatics Stronghold - Perfect Matchings and RNA Secondary Structures
// https://rosalind.info/problems/pmch/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    out << std::fixed << std::setprecision(0)
        << numberOfPerfectMatchings(fasta.second.front()) << "\n";
}

} // namespace

REGISTER_TASK("pmch", "Perfect Matchings and RNA Secondary Structures", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_pmch.txt", run);
