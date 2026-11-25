// Bioinformatics Stronghold - Open Reading Frames
// https://rosalind.info/problems/orf/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    tasks::printLines(out, proteinCandidates(fasta.second.front()));
}

} // namespace

REGISTER_TASK("orf", "Open Reading Frames", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_orf.txt", run);
