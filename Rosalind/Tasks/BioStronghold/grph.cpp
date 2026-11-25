// Bioinformatics Stronghold - Overlap Graphs
// https://rosalind.info/problems/grph/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    for (const auto& edge : adjacencyO3(fasta.second))
    {
        out << fasta.first[edge.first] << " " << fasta.first[edge.second] << "\n";
    }
}

} // namespace

REGISTER_TASK("grph", "Overlap Graphs", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_grph.txt", run);
