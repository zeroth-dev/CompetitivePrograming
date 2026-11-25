// Bioinformatics Stronghold - Finding a Motif in DNA
// https://rosalind.info/problems/subs/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    std::string sequence, motif;
    std::getline(in, sequence);
    std::getline(in, motif);
    if (!sequence.empty() && sequence.back() == '\r') sequence.pop_back();
    if (!motif.empty() && motif.back() == '\r') motif.pop_back();
    tasks::printRange(out, findSubstring(sequence, motif));
}

} // namespace

REGISTER_TASK("subs", "Finding a Motif in DNA", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_subs.txt", run);
