#include "TaskRegistry.h"

#include <algorithm>
#include <cctype>

namespace tasks {

namespace {

std::string toLower(std::string text)
{
    std::transform(text.begin(), text.end(), text.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

} // namespace

// Function-local static, so the registry is created on first use. Tasks
// register during static initialisation and the order of that is not
// defined across translation units, which would make a plain global
// unsafe to touch.
Registry& Registry::instance()
{
    static Registry registry;
    return registry;
}

void Registry::add(const Task& task)
{
    _tasks.push_back(task);
}

const Task* Registry::find(const std::string& id) const
{
    const std::string wanted = toLower(id);
    for (const Task& task : _tasks)
    {
        if (toLower(task.id) == wanted) return &task;
    }
    return nullptr;
}

} // namespace tasks
