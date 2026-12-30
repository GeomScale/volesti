## Compilation

This example demonstrates how to compute the volume of an H-polytope
using different randomized algorithms provided by volesti.

It is recommended to build the example using an out-of-source build.

```bash
mkdir build
cd build
cmake ..
make -j$(nproc)
```  

## Running

The executable reads `data/cube10.ine` relative to the current directory, so
run it from the source directory of this example:
```bash
./build/hpolytopeVolume
```
The program computes the volume of a 4-dimensional H-polytope using
different randomized algorithms. Due to the randomized nature of the
methods, results may vary slightly between different runs.
