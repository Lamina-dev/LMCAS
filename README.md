# LMCAS

LMCAS is Lamina's computer algebra system. Use it from the command line or [C++](include/lmcas/).

## Build

Requires CMake 3.26+, Ninja and a C11/C++17 compiler.

```sh
git clone --recurse-submodules https://github.com/Lamina-dev/LMCAS.git
cd LMCAS
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --target lmcas_cli
```

To use the kernel from C++17, add the source tree with `add_subdirectory(LMCAS)` and link your target to `LMCASKernel::kernel`.

## Examples

```sh
./build/bin/lmcas_cli eval 'sqrt(2)' --precision 50
./build/bin/lmcas_cli simplify 'x/x'
./build/bin/lmcas_cli diff 'sin(x)^2' x
./build/bin/lmcas_cli integrate 'x^2' x 0 1
./build/bin/lmcas_cli limit 'sin(x)/x' x 0
./build/bin/lmcas_cli solve 'x^2=1' x
./build/bin/lmcas_cli series 'exp(x)' x 5
```

Omit both bounds for an indefinite integral. `solve` defaults to real solutions; use `--domain complex` for complex roots or `roots` for polynomial multiplicities.

Run `lmcas_cli help all` for the command list or `lmcas_cli help solve` for one command. Use `-` in place of the expression to read from stdin.

## Tests

The reference build requires Python 3 and downloads libmpdec.

```sh
export LMMC_DECIMAL_REFERENCE_LIBRARY="$(python3 LMMC/cmake/build_decimal_reference.py --output-dir build/mpdec)"
cmake --preset strict-debug
cmake --build --preset strict-debug
ctest --preset strict-debug
```

LMCAS by Ziyang Bai uses [LMMC](https://github.com/Lamina-dev/LMMC) and Jecricho Knox's [LMMP](https://github.com/Lamina-dev/LMMP).

[License](LICENSE)
