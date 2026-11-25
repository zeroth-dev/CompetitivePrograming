// Project Euler - 10001st Prime
// https://projecteuler.net/problem=7
#include <vector>

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

// Primes up to maxNumber, stopping early once `wanted` of them are known.
std::vector<long long int> generateSieve(long long int maxNumber, std::size_t wanted)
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
            if (primes.size() > wanted) return primes;
        }
    }
    return primes;
}

void run(std::istream&, std::ostream& out)
{
    const std::size_t wanted = 10001;

    // No bound on the n-th prime is assumed: start at n^2 and widen until the
    // sieve has produced enough primes.
    long long int searchLimit = static_cast<long long int>(wanted) * static_cast<long long int>(wanted);
    auto primes = generateSieve(searchLimit, wanted);
    while (primes.size() < wanted)
    {
        searchLimit *= 10;
        primes = generateSieve(searchLimit, wanted);
    }
    out << primes[wanted - 1] << "\n";
}

} // namespace

REGISTER_TASK("p07", "10001st Prime", "Project Euler",
              nullptr, run);
