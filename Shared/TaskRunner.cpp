#include "TaskRunner.h"

#include "TaskRegistry.h"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace tasks {

namespace {

bool directoryExists(const std::string& path)
{
    std::error_code error; // the non-throwing overload: a missing path is not an error here
    return std::filesystem::is_directory(path, error);
}

// Walks up from the working directory looking for the data folder, so the
// program behaves the same whether it was started by Visual Studio (working
// directory = project folder) or by double-clicking the built executable.
std::string locateDataRoot(const std::string& name)
{
    std::string prefix;
    for (int level = 0; level < 4; ++level)
    {
        const std::string candidate = prefix + name;
        if (directoryExists(candidate)) return candidate + "/";
        prefix += "../";
    }
    // Nothing found: return the plain name so the failure shows up as a
    // "cannot open <file>" message naming the path we actually tried.
    return name + "/";
}

std::vector<const Task*> tasksInMenuOrder()
{
    std::vector<const Task*> ordered;
    for (const Task& task : Registry::instance().all())
    {
        ordered.push_back(&task);
    }
    std::stable_sort(ordered.begin(), ordered.end(),
        [](const Task* lhs, const Task* rhs) {
            const int byGroup = std::string(lhs->group).compare(rhs->group);
            if (byGroup != 0) return byGroup < 0;
            return std::string(lhs->id) < std::string(rhs->id);
        });
    return ordered;
}

void printMenu(const std::vector<const Task*>& ordered)
{
    std::cout << "\n";
    std::string currentGroup;
    for (std::size_t i = 0; i < ordered.size(); ++i)
    {
        const Task& task = *ordered[i];
        if (task.group != currentGroup)
        {
            currentGroup = task.group;
            std::cout << "\n  " << currentGroup << "\n";
            std::cout << "  " << std::string(currentGroup.size(), '-') << "\n";
        }
        std::cout << "  " << std::setw(3) << (i + 1) << ". "
                  << std::left << std::setw(8) << task.id << std::right
                  << task.title << "\n";
    }
    std::cout << "\n  Enter a task code (e.g. " << (ordered.empty() ? "inv" : ordered.front()->id)
              << "), a number, 'list' to show this menu again, or 'q' to quit.\n";
}

void runTask(const Task& task, const std::string& dataRoot)
{
    std::cout << "\n=== " << task.id << " - " << task.title << " ===\n";

    std::ifstream fileInput;
    std::istringstream emptyInput;
    std::istream* input = &emptyInput;

    if (task.inputFile != nullptr)
    {
        const std::string path = dataRoot + task.inputFile;
        fileInput.open(path, std::ios::binary);
        if (!fileInput.is_open())
        {
            std::cout << "Failed to open input file: " << path << "\n";
            return;
        }
        std::cout << "Input: " << path << "\n\n";
        input = &fileInput;
    }

    const auto started = std::chrono::steady_clock::now();
    // A task that throws should drop us back at the menu, not take the whole
    // program down. BigInteger throws string literals, hence the catch-all.
    try
    {
        task.run(*input, std::cout);
    }
    catch (const std::exception& error)
    {
        std::cout.flush();
        std::cout << "\n" << task.id << " threw: " << error.what() << "\n";
        return;
    }
    catch (const char* error)
    {
        std::cout.flush();
        std::cout << "\n" << task.id << " threw: " << error << "\n";
        return;
    }
    catch (...)
    {
        std::cout.flush();
        std::cout << "\n" << task.id << " threw an unknown exception.\n";
        return;
    }
    const auto finished = std::chrono::steady_clock::now();

    const auto elapsed =
        std::chrono::duration_cast<std::chrono::milliseconds>(finished - started);
    std::cout << "\n[" << task.id << " finished in " << elapsed.count() << " ms]\n";
}

} // namespace

int runMenu(const std::string& dataRootName)
{
    const std::vector<const Task*> ordered = tasksInMenuOrder();
    if (ordered.empty())
    {
        std::cout << "No tasks are registered.\n";
        return 1;
    }

    const std::string dataRoot = locateDataRoot(dataRootName);
    printMenu(ordered);

    std::string choice;
    while (true)
    {
        std::cout << "\n> ";
        if (!std::getline(std::cin, choice)) break;

        // Trim surrounding whitespace.
        const std::size_t first = choice.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;
        const std::size_t last = choice.find_last_not_of(" \t\r\n");
        choice = choice.substr(first, last - first + 1);

        if (choice == "q" || choice == "quit" || choice == "exit") break;
        if (choice == "list" || choice == "?" || choice == "help")
        {
            printMenu(ordered);
            continue;
        }

        // A bare number selects by menu position.
        if (choice.find_first_not_of("0123456789") == std::string::npos)
        {
            const long index = std::stol(choice);
            if (index >= 1 && static_cast<std::size_t>(index) <= ordered.size())
            {
                runTask(*ordered[static_cast<std::size_t>(index) - 1], dataRoot);
                continue;
            }
            std::cout << "No task number " << index << ". Type 'list' to see the menu.\n";
            continue;
        }

        if (const Task* task = Registry::instance().find(choice))
        {
            runTask(*task, dataRoot);
            continue;
        }

        std::cout << "Unknown task '" << choice << "'. Type 'list' to see the menu.\n";
    }

    return 0;
}

} // namespace tasks
