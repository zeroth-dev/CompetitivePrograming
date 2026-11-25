#ifndef SHARED_TASKRUNNER_H
#define SHARED_TASKRUNNER_H

#include <string>

namespace tasks {

// Prints the registered tasks grouped by `group`, then repeatedly asks the
// console for a task to run until the user quits. Returns the process exit
// code, so main() can be a one-liner.
//
// `dataRootName` is the folder holding the input files (e.g. "Data"). It is
// looked up relative to the working directory, and then a few levels up, so
// the program works both when Visual Studio starts it in the project folder
// and when the built executable is launched from its output folder.
int runMenu(const std::string& dataRootName = "Data");

} // namespace tasks

#endif // SHARED_TASKRUNNER_H
