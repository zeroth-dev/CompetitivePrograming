// Project Euler - Multiples of 3 or 5
// https://projecteuler.net/problem=1

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

void run(std::istream&, std::ostream& out)
{
    // The sum of all multiples of 3 or 5 below the limit can be calculated
    // directly: sum the multiples of 3 and of 5, then subtract the multiples
    // of 15, which were counted twice.
    const int limit = 1000;
    const int lastMultipleOf3 = ((limit - 1) / 3) * 3;
    const int lastMultipleOf5 = ((limit - 1) / 5) * 5;
    const int lastMultipleOf15 = ((limit - 1) / 15) * 15;

    const int sum3 = (lastMultipleOf3 / 3) * (3 + lastMultipleOf3) / 2;
    const int sum5 = (lastMultipleOf5 / 5) * (5 + lastMultipleOf5) / 2;
    const int sum15 = (lastMultipleOf15 / 15) * (15 + lastMultipleOf15) / 2;

    out << sum3 + sum5 - sum15 << "\n";
}

} // namespace

REGISTER_TASK("p01", "Multiples of 3 or 5", "Project Euler",
              nullptr, run);
