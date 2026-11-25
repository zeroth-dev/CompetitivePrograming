// Bioinformatics Stronghold - Computing GC Content
// https://rosalind.info/problems/gc/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    const auto fasta = processFasta(in);
    std::size_t best = 0;
    double bestContent = -1.0;
    for (std::size_t i = 0; i < fasta.second.size(); ++i)
    {
        const double content = GC_content(fasta.second[i]);
        if (content > bestContent)
        {
            bestContent = content;
            best = i;
        }
    }
    out << fasta.first[best] << "\n";
    out << std::fixed << std::setprecision(6) << bestContent << "\n";
}

} // namespace

REGISTER_TASK("gc", "Computing GC Content", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_gc.txt", run);
