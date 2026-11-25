// Algorithmic Heights - Fibonacci Numbers
// https://rosalind.info/problems/fibo/
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int n = 0;
    in >> n;
    out << fibo(n) << "\n";
}

} // namespace

REGISTER_TASK("fibo", "Fibonacci Numbers", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_fibo.txt", run);
