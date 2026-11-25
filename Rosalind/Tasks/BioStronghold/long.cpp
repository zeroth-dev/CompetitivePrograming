// Bioinformatics Stronghold - Genome Assembly as Shortest Superstring
// https://rosalind.info/problems/long/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    // NOTE: superString() is known to be incomplete - treat the output as a
    // work in progress rather than an accepted answer.
    out << superString(fasta.second) << "\n";
}

} // namespace

REGISTER_TASK("long", "Genome Assembly as Shortest Superstring", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_long.txt", run);
