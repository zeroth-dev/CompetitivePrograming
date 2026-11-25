// Project Euler - Sum Square Difference
// https://projecteuler.net/problem=6

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

void run(std::istream&, std::ostream& out)
{
    const long long int n = 100;

    const long long int sumOfNums = n * (n + 1) / 2;
    const long long int sumOfNumsSquared = sumOfNums * sumOfNums;
    const long long int sumOfSquaredNums = n * (2 * n + 1) * (n + 1) / 6;

    out << "sum of squares:   " << sumOfSquaredNums << "\n";
    out << "square of sum:    " << sumOfNumsSquared << "\n";
    out << "difference:       " << sumOfNumsSquared - sumOfSquaredNums << "\n";
}

} // namespace

REGISTER_TASK("p06", "Sum Square Difference", "Project Euler",
              nullptr, run);
