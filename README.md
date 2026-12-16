# General Feature Format Parser In C++ | SP (SpeedParse)
This is a project I'm doing while I study the biotechnology field basics.
The architecture is very simple, I store the entire gff on a string and then every future operation is done using string_view, so we keep everything zero-copy as much as possible
On my hardware this can take anywhere from 4s to 18s to run the main function, and this was tested on a 5400RPM HDD.
A future feature is a CSV export that works with Neo4J's `neo4j-admin database import`

## Compiling & Running
> [!NOTE]
> Please use the LLVM toolchain for the best performance.  
> This project uses feature from modern C++ so standard C++23 is recommended!  
> Use -O3 and march=native for best performance on your hardware.  

```bash
mkdir build
clang++ ./src/main.cpp -O3 -march=native -std=c++23 -o ./build/sp.exe
./build/sp.exe <file-path>
```