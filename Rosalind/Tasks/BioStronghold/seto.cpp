// Bioinformatics Stronghold - Introduction to Set Operations
// https://rosalind.info/problems/seto/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int universeSize = 0;
    in >> universeSize;
    const auto setA = processSet(in);
    const auto setB = processSet(in);

    // A+B, A and B, A-B, B-A, complement of A, complement of B
    for (const auto& result : setOperations(universeSize, setA, setB))
    {
        out << "{";
        for (std::size_t i = 0; i < result.size(); ++i)
        {
            if (i > 0) out << ", ";
            out << result[i];
        }
        out << "}\n";
    }
}

} // namespace

REGISTER_TASK("seto", "Introduction to Set Operations", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_seto.txt", run);
