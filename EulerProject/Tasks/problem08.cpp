// Project Euler - Largest Product in a Series
// https://projecteuler.net/problem=8
#include <string>

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    // The input is the 1000-digit number, split across lines.
    std::string digits, currentLine;
    while (in >> currentLine)
    {
        digits += currentLine;
    }

    const int windowSize = 13;
    long long int largestProduct = 0;
    for (int i = 0; i + windowSize <= static_cast<int>(digits.size()); i++)
    {
        long long int currProduct = 1;
        // Start from the last digit of the window: hitting a zero there lets
        // us skip the furthest ahead.
        for (int offset = windowSize - 1; offset >= 0; offset--)
        {
            currProduct *= static_cast<int>(digits[i + offset] - '0');
            if (currProduct == 0)
            {
                i += offset;
                break;
            }
            if (currProduct > largestProduct)
            {
                largestProduct = currProduct;
            }
        }
    }
    out << largestProduct << "\n";
}

} // namespace

REGISTER_TASK("p08", "Largest Product in a Series", "Project Euler",
              "problem08.txt", run);
