// Bioinformatics Stronghold - Counting Point Mutations
// https://rosalind.info/problems/hamm/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    std::string first, second;
    std::getline(in, first);
    std::getline(in, second);
    if (!first.empty() && first.back() == '\r') first.pop_back();
    if (!second.empty() && second.back() == '\r') second.pop_back();
    out << hammingDistance(first, second) << "\n";
}

} // namespace

REGISTER_TASK("hamm", "Counting Point Mutations", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_hamm.txt", run);
