# General Feature Format Parser In C++ | SP (SpeedParse)
This is a project I'm doing while I study the biotechnology field basics.
The architecture is very simple, I store the entire gff on a string and then every future operation is done using string_view, so we keep everything zero-copy as much as possible


## Features:
- Zero-copy gff reading and in-memory manipulation
- Export to csv files compatible with `neo4j-admin database import`

## "Benchmarks"
On my hardware: Ryzen 5 3500U, 12GB Ram, 5400 RPM HDD, using the GRCh38 db it gives the following results
```
Total Genes: 59652
Functional Genes: 42751
Protein Coding Genes: 19876
Transcribed RNAs: 182374
-----------------
Elapsed Time Importing: 16339ms
Elapsed Time Filtering: 136ms
Elapsed Time Exporting CSV: 23931ms
Elapsed Time Counting: 157ms
-----------------
```

## Compiling & Running
> [!NOTE]
> Please use the LLVM toolchain for the best performance.  
> This project uses features from modern C++ so standard C++23 is recommended!  
> Use -O3 and march=native for best performance on your hardware.  

```bash
mkdir build
clang++ ./src/main.cpp -O3 -march=native -std=c++23 -o ./build/sp.exe
./build/sp.exe <file-path>
```

## Neo4J Import Example
```bash
.\bin\neo4j-admin.bat database import full human-genome --nodes=<path-to-import-nodes.csv> --relationships=<path-to-import-relationships.csv>
```

## Credits
[csv-parser](https://github.com/vincentlaucsb/csv-parser) | Used for writing csv files