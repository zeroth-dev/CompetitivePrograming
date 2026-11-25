#ifndef SHARED_OUTPUT_H
#define SHARED_OUTPUT_H

#include <ostream>
#include <utility>
#include <vector>

// Small printing helpers, so a task file does not have to spell out a loop
// just to show its answer.
namespace tasks {

// "1 2 3" - the format almost every Rosalind answer wants.
template <typename Container>
void printRange(std::ostream& out, const Container& values, char separator = ' ')
{
    bool first = true;
    for (const auto& value : values)
    {
        if (!first) out << separator;
        out << value;
        first = false;
    }
    out << "\n";
}

// One line per element.
template <typename Container>
void printLines(std::ostream& out, const Container& values)
{
    for (const auto& value : values)
    {
        out << value << "\n";
    }
}

// "1 2" per pair, one pair per line - adjacency lists and index pairs.
template <typename First, typename Second>
void printPairs(std::ostream& out, const std::vector<std::pair<First, Second>>& pairs)
{
    for (const auto& pair : pairs)
    {
        out << pair.first << " " << pair.second << "\n";
    }
}

} // namespace tasks

#endif // SHARED_OUTPUT_H
