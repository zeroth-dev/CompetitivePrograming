// Bioinformatics Stronghold - Consensus and Profile
// https://rosalind.info/problems/cons/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    const auto profile = DNAConcensus(fasta.second);

    out << profile.second << "\n";
    const char bases[] = { 'A', 'C', 'G', 'T' };
    for (int base = 0; base < 4; ++base)
    {
        out << bases[base] << ":";
        for (const auto& column : profile.first)
        {
            out << " " << column[base];
        }
        out << "\n";
    }
}

} // namespace

REGISTER_TASK("cons", "Consensus and Profile", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_cons.txt", run);
