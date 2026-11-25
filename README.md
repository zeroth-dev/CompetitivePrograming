This repo is a showcase of solutions to various websites for programming exercises.
Each folder/project is dedicated to a specific website (Rosalind can be used for some parts of competitive programming)

## Layout

```
CompetitivePrograming.sln
Shared/                    code and build settings used by every project
  TaskRegistry.h/.cpp      the registry every task registers itself with
  TaskRunner.h/.cpp        the console menu
  Output.h                 printing helpers
  Toolset.props            platform toolset, shared by all projects
  Common.props             C++ standard, warnings, include paths
Rosalind/                  https://rosalind.info
  main.cpp                 opens the menu
  Common/                  algorithms, bio solutions, graph and I/O helpers
  Tasks/AlgorithmicHeights/ one file per exercise
  Tasks/BioStronghold/      one file per exercise
  Data/                    the input files, mirroring Tasks/
EulerProject/              https://projecteuler.net
  main.cpp                 opens the menu
  Tasks/                   problemNN.cpp, one file per problem
  Data/                    inputs for the problems that have one
```

## Running

Set either project as the startup project and press F5. The program lists
every registered task grouped by problem set; type a task code (`inv`,
`p07`), or its menu number, to run it. `list` reprints the menu, `q` quits.
Nothing needs recompiling to switch between tasks.

The debugger working directory is the project folder, so input paths are
relative to it. The menu also searches a few levels up for the `Data` folder,
so the built executable works when launched directly.

## Adding a task

Add one file under `Tasks/`, then add it to the project in Solution Explorer.
That is the whole procedure - no existing file has to be edited.

```cpp
#include "Common/Algorithms.hpp"
#include "Common/Io.hpp"
#include "Output.h"
#include "TaskRegistry.h"

namespace {

void run(std::istream& in, std::ostream& out)
{
    int count = 0;
    in >> count;
    out << inv(readList<int>(in, count)) << "\n";
}

} // namespace

REGISTER_TASK("inv", "Counting Inversions", "Algorithmic Heights",
              "AlgorithmicHeights/rosalind_inv.txt", run);
```

The last argument of `REGISTER_TASK` is the input file, relative to the
project's `Data` folder, or `nullptr` for a task that reads nothing. The
registration happens before `main()` runs, which is why nothing else needs to
know the task exists.

This only works while the task files are compiled straight into the
executable. Moving them into a static library would let the linker drop object
files that nothing references, and those tasks would quietly disappear from
the menu.

## Known gaps

- `pper` throws: `BigInteger` multiplication does not handle operands of very
  different lengths yet.
- `deg` omits nodes of degree zero.
- `long` (shortest superstring) is incomplete.
- `fib2` (mortal rabbits) and `mprt` (needs UniProt downloads via
  `Common/Networking.hpp`, which wants curlpp) have input files but no task.
- `Common/Bio.hpp` has `using namespace std;` at file scope, which leaks into
  every file that includes it.
