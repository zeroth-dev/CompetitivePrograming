// Project Euler - Special Pythagorean Triplet
// https://projecteuler.net/problem=9

#include <istream>
#include <ostream>

#include "TaskRegistry.h"

namespace {

void run(std::istream&, std::ostream& out)
{
    // Solved on paper rather than by search. Every Pythagorean triple comes
    // from (m^2 - n^2)^2 + (2mn)^2 = (m^2 + n^2)^2 for positive integers
    // m > n. Setting a + b + c = 1000 and solving the resulting Diophantine
    // equation gives m = 20, n = 5.
    const int m = 20, n = 5;
    const int a = m * m - n * n;
    const int b = 2 * m * n;
    const int c = m * m + n * n;

    out << "a = " << a << ", b = " << b << ", c = " << c << "\n";
    out << "a + b + c = " << a + b + c << "\n";
    out << "a * b * c = " << a * b * c << "\n";
}

} // namespace

REGISTER_TASK("p09", "Special Pythagorean Triplet", "Project Euler",
              nullptr, run);
