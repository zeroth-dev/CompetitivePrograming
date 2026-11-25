#ifndef SHARED_TASKREGISTRY_H
#define SHARED_TASKREGISTRY_H

#include <iosfwd>
#include <string>
#include <vector>

// A "task" is one exercise from one website.
//
// Each task lives in its own .cpp file under Tasks/, declares a single
// function with the signature below, and registers itself with the
// REGISTER_TASK macro at the bottom of that file. Nothing else in the
// project needs to know the task exists: the registration happens during
// static initialisation, before main() runs, so the task simply shows up
// in the menu.
//
// NOTE: self-registration only works because the task .cpp files are
// compiled directly into the executable. If these projects are ever turned
// into static libraries, the linker will discard object files that nothing
// explicitly references, and the tasks will silently vanish from the menu.
namespace tasks {

// Every task reads its input from `in` and writes its answer to `out`.
// Tasks with no input file get an empty stream, which keeps the signature
// uniform.
using TaskFn = void (*)(std::istream& in, std::ostream& out);

struct Task
{
    const char* id;        // short code used to pick the task, e.g. "inv", "p07"
    const char* title;     // human-readable name shown in the menu
    const char* group;     // menu grouping, e.g. "Algorithmic Heights"
    const char* inputFile; // path relative to the data root; nullptr if none
    TaskFn run;
};

class Registry
{
public:
    static Registry& instance();

    void add(const Task& task);

    const std::vector<Task>& all() const { return _tasks; }

    // Returns nullptr when no task carries this id (case-insensitive).
    const Task* find(const std::string& id) const;

private:
    Registry() = default;

    std::vector<Task> _tasks;
};

// Helper whose constructor does the registering. Declaring one of these at
// file scope is what gets a task into the registry.
struct Registrar
{
    explicit Registrar(const Task& task) { Registry::instance().add(task); }
};

} // namespace tasks

// Register the task implemented by `fn` in the current file.
//
//   REGISTER_TASK("inv", "Counting Inversions", "Algorithmic Heights",
//                 "AlgorithmicHeights/rosalind_inv.txt", run);
//
// `inputFile` may be nullptr for tasks that need no input.
#define REGISTER_TASK(id, title, group, inputFile, fn)      \
    namespace {                                             \
    const ::tasks::Registrar registrar_for_##fn{            \
        ::tasks::Task{ (id), (title), (group), (inputFile), &fn } }; \
    }

#endif // SHARED_TASKREGISTRY_H
