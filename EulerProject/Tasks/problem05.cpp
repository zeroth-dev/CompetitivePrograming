// Project Euler - Smallest Multiple
// https://projecteuler.net/problem=5
#include <vector>

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

// For each prime up to maxNumber, the highest power of it that is still
// within range - multiplying those gives the least common multiple of
// 1..maxNumber.
std::vector<long long int> generateModifiedSieve(long long int maxNumber)
{
    std::vector<long long int> primePowers;
    std::vector<bool> markedList(maxNumber + 1, true);
    for (long long int i = 2; i <= maxNumber; i++)
    {
        if (markedList[i])
        {
            for (long long int temp = i + i; temp <= maxNumber; temp += i)
            {
                markedList[temp] = false;
            }
            long long int largestPrimePower = i;
            while (largestPrimePower <= maxNumber)
            {
                largestPrimePower *= i;
            }
            primePowers.push_back(largestPrimePower / i);
        }
    }
    return primePowers;
}

void run(std::istream&, std::ostream& out)
{
    const long long int divisibleUpTo = 20;
    long long int solution = 1;
    for (long long int primePower : generateModifiedSieve(divisibleUpTo))
    {
        solution *= primePower;
    }
    out << solution << "\n";
}

} // namespace

REGISTER_TASK("p05", "Smallest Multiple", "Project Euler",
              nullptr, run);
