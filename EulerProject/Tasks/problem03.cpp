// Project Euler - Largest Prime Factor
// https://projecteuler.net/problem=3
#include <cmath>
#include <vector>

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

// Primes up to maxNumber, by sieve of Eratosthenes.
std::vector<long long int> generateSieve(long long int maxNumber)
{
    std::vector<long long int> primes;
    std::vector<bool> markedList(maxNumber + 1, true);
    for (long long int i = 2; i <= maxNumber; i++)
    {
        if (markedList[i])
        {
            for (long long int temp = i + i; temp <= maxNumber; temp += i)
            {
                markedList[temp] = false;
            }
            primes.push_back(i);
        }
    }
    return primes;
}

void run(std::istream&, std::ostream& out)
{
    const long long int target = 600851475143LL;

    // Every composite has a prime factor no larger than its square root, so
    // a sieve up to sqrt(target) is enough.
    const auto primes = generateSieve(static_cast<long long int>(std::sqrt(static_cast<double>(target))));

    // Walking back from the largest candidate gives the largest prime divisor.
    for (auto it = primes.rbegin(); it != primes.rend(); ++it)
    {
        if (target % *it == 0)
        {
            out << *it << "\n";
            return;
        }
    }
    out << "No prime factor found below the square root.\n";
}

} // namespace

REGISTER_TASK("p03", "Largest Prime Factor", "Project Euler",
              nullptr, run);
