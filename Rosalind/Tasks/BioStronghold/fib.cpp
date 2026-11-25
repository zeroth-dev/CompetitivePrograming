// Bioinformatics Stronghold - Rabbits and Recurrence Relations
// https://rosalind.info/problems/fib/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int months = 0, litterSize = 0;
    in >> months >> litterSize;
    out << getFib_n_k(months, litterSize) << "\n";
}

} // namespace

REGISTER_TASK("fib", "Rabbits and Recurrence Relations", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_fib.txt", run);
