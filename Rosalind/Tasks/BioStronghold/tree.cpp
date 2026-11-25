// Bioinformatics Stronghold - Completing a Tree
// https://rosalind.info/problems/tree/
#include <iomanip>

#include "Common/Bio.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int nodeNumber = 0;
    in >> nodeNumber;

    // edgesToCompleteTree() indexes its matrix from zero, so node ids are
    // shifted down by one. The edge count is not given: read to end of file.
    std::vector<std::vector<int>> adjMatrix(nodeNumber, std::vector<int>(nodeNumber, 0));
    int from = 0, to = 0;
    while (in >> from >> to)
    {
        adjMatrix[from - 1][to - 1] = 1;
        adjMatrix[to - 1][from - 1] = 1;
    }
    out << edgesToCompleteTree(adjMatrix) << "\n";
}

} // namespace

REGISTER_TASK("tree", "Completing a Tree", "Bioinformatics Stronghold",
              "BioStronghold/rosalind_tree.txt", run);
