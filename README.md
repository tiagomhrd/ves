# ves (Virtual Element Spaces)

This is a library containing helper functions and structures for the implementation of virtual element methods.

The principle of the library is to provide the main projectors for different VEM formulations.

## Available formulations

### Two dimensions

For two-dimensional elements there are three formulations of the method available:

* [Modified VEM](https://www.sciencedirect.com/science/article/pii/S0898122113003179#s000015) (`V2D`)

* [Serendipity VEM](https://www.sciencedirect.com/science/article/pii/S0045793016300391) (`SV2D`)

* [Serendipity Enlarged Enhanced VEM](https://arxiv.org/abs/2210.02653) (`SE2V2D`)


The main workflow to work with these formulations is to provide them with a polygon (`std::vector<Eigen::Vector2d>`) and the desired element order, and have the projectors associated with this formulation computed and available.

The idea is for this to be used alongside the [Projector Assembly](https://www.scipedia.com/public/Moherdaui_et_al_2024a) procedure to instrumentalize into full blown implementations of VEM.

Example usage:
```cpp
#include "ves.h"

#include <iostream>
#include <vector>

int main() {
    constexpr int k = 2; // Order of the elements
    // Vertices ordered counterclockwise
    const std::vector<Eigen::Vector2d> poly{{0., 0.}, {1., 0.}, {1., 1.}, {.5, 1.5}, {0., 1.}};

    {
        const ves::V2D VE(poly, k);
        // H^1 semi-norm projector \Pi^\nabla_k
        const Eigen::MatrixXd PiGrad = VE.PiGrad();
        // L^2 projector \Pi^0_k
        const Eigen::MatrixXd Pi0 = VE.Pi0();

        std::cout << "V2D\n" << PiGrad << "\n\n" << Pi0 << "\n\n";
    }

    {
        const ves::SV2D VE(poly, k);
        // Order of polynomial space associated with internal degrees of freedom (-1 if there are none)
        const int innerOrder = VE.InnerOrder();
        // L^2 projector \Pi^0_k
        const Eigen::MatrixXd Pi0 = VE.Pi0();
        // L^2 projector of x-derivative \Pi^0_{k-1}\partial_x
        const Eigen::MatrixXd Pi0Dx = VE.Pi0Dx();
        // L^2 projector of y-derivative \Pi^0_{k-1}\partial_y
        const Eigen::MatrixXd Pi0Dy = VE.Pi0Dy();

        std::cout << "SV2D, inner order " << innerOrder << "\n" << Pi0 << "\n\n" << Pi0Dx << "\n\n" << Pi0Dy << "\n\n";
    }

    {
        const ves::SE2V2D VE(poly, k);
        // Order of polynomial space employed in derivative projectors
        const int gradOrder = VE.SFGradOrder();
        // Order of polynomial space associated with internal degrees of freedom (-1 if there are none)
        const int innerOrder = VE.InnerOrder();
        // L^2 projector \Pi^0_k
        const Eigen::MatrixXd Pi0 = VE.Pi0();
        // L^2 projector of x-derivative \Pi^0_{gradOrder}\partial_x
        const Eigen::MatrixXd Pi0Dx = VE.Pi0Dx();
        // L^2 projector of y-derivative \Pi^0_{gradOrder}\partial_y
        const Eigen::MatrixXd Pi0Dy = VE.Pi0Dy();

        std::cout << "SE2V2D, gradient order " << gradOrder << ", inner order " << innerOrder << "\n"
                  << Pi0 << "\n\n" << Pi0Dx << "\n\n" << Pi0Dy << "\n";
    }
}
```

### Three dimensions

This part is still in development.

So far, the Modified VEM is available (`V3D`, with its faces given as `V3D_Face`). Ideally the same three formulations will be available.

## Building

The library is written in C++17. Its dependencies, [Eigen](https://eigen.tuxfamily.org), [Mnl](https://github.com/tiagomhrd/mnl) and [Ptp](https://github.com/tiagomhrd/ptp), are submodules, so clone it recursively:
```bash
git clone --recursive https://github.com/tiagomhrd/ves.git
```

In an existing clone, get them (or update them after a pull) with:
```bash
git submodule update --init --recursive
```

### Using it in your project

With CMake (3.23.1 or newer), assuming the repository is in `third_party/ves`:
```cmake
add_subdirectory(third_party/ves/third_party/ptp/ptp)
add_subdirectory(third_party/ves/ves)

target_link_libraries(your_target ves)
target_include_directories(your_target PRIVATE third_party/ves/ves/src third_party/ves/third_party)
```
Then use `#include "ves.h"`.

The second include path is the one with the version of Eigen that `ves` is compiled with. Ptp has its own copy, which may be a different version, so do not leave this path out.

### Running the tests

The tests use [Catch2](https://github.com/catchorg/Catch2), which is included in `third_party`. With CMake, from the root of the repository:
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```
The executable is `build/tests/tests`, or `build\tests\Release\tests.exe` with Visual Studio.

On Windows, `GenerateProject.bat` generates a Visual Studio 2022 solution in `build` using the [Premake](https://premake.github.io/) executable included in `third_party`. To use another version, change the action in that file to one of the [available options](https://premake.github.io/docs/Using-Premake#using-premake-to-generate-project-files).
