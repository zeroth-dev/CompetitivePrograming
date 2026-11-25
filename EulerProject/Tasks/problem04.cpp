// Project Euler - Largest Palindrome Product
// https://projecteuler.net/problem=4
#include <string>

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

bool isPalindrome(long number)
{
    // The digits do not have to be collected in order: a palindrome reads the
    // same either way.
    std::string digits;
    while (number > 0)
    {
        digits.push_back(static_cast<char>('0' + (number % 10)));
        number /= 10;
    }
    for (std::size_t i = 0; i < digits.size() / 2; i++)
    {
        if (digits[i] != digits[digits.size() - 1 - i]) return false;
    }
    return true;
}

void run(std::istream&, std::ostream& out)
{
    // Assume the answer has six digits, which makes both factors of the form
    // 9xy, and check every pair of two-digit tails from the top down.
    long largest = 0;
    int largestFirst = 0, largestSecond = 0;
    for (int firstNum = 99; firstNum >= 10; firstNum--)
    {
        for (int secNum = firstNum; secNum >= 10; secNum--)
        {
            const long candidate = (900L + firstNum) * (900L + secNum);
            if (isPalindrome(candidate) && candidate > largest)
            {
                largest = candidate;
                largestFirst = 900 + firstNum;
                largestSecond = 900 + secNum;
            }
        }
    }
    out << largest << " = " << largestFirst << " * " << largestSecond << "\n";
}

} // namespace

REGISTER_TASK("p04", "Largest Palindrome Product", "Project Euler",
              nullptr, run);
