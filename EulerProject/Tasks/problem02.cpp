// Project Euler - Even Fibonacci Numbers
// https://projecteuler.net/problem=2

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

void run(std::istream&, std::ostream& out)
{
    const long long int limit = 4000000;
    long long int finalSum = 2;
    long long int fiboN2 = 1;
    long long int fiboN1 = 2;
    long long int currFibo = 0;
    while (currFibo < limit)
    {
        currFibo = fiboN2 + fiboN1;
        fiboN2 = fiboN1;
        fiboN1 = currFibo;
        if (currFibo % 2 == 0)
        {
            finalSum += currFibo;
        }
    }
    out << finalSum << "\n";
}

} // namespace

REGISTER_TASK("p02", "Even Fibonacci Numbers", "Project Euler",
              nullptr, run);
