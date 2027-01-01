# Installing LetzElPhC

## Mandatory Requirements

* **GNU Make**
* **C99 compiler** with complex number support (e.g., GCC, Clang, Intel oneAPI `icx`, AMD AOCC)
* **MPI implementation** supporting MPI standard 2.1 or newer (e.g., Open MPI, MPICH, Intel MPI)
* **FFTW-3** or **Intel oneAPI MKL**
* **HDF5** and **NetCDF-C** libraries with **Parallel I/O support** (compiled with MPI)
* **BLAS & LAPACK** (e.g., OpenBLAS, BLIS, Intel MKL, or macOS Accelerate)

## Build Steps

1. Clone the repository:
   ```bash
   git clone https://github.com/yambo-code/LetzElPhC.git
   cd LetzElPhC
   ```

2. Copy a matching template from `sample_config/` to `src/make.inc`:

    === "GCC + OpenMP (Linux / HPC)"

        ```bash
        cp sample_config/make_gcc_omp.inc src/make.inc
        export FFTW3_DIR=/path/to/fftw
        export BLAS_LIB_DIR=/path/to/openblas/lib
        export NETCDF_DIR=/path/to/parallel-netcdf-c
        export HDF5_DIR=/path/to/parallel-hdf5
        ```

    === "Intel oneAPI + MKL"

        ```bash
        cp sample_config/make_intel_omp.inc src/make.inc
        export NETCDF_DIR=/path/to/parallel-netcdf-c
        export HDF5_DIR=/path/to/parallel-hdf5
        ```

        `make_intel_omp.inc` sets `CC := mpiicx` for Intel oneAPI. For older classic Intel toolchains, change it to `CC := mpiicc`. Make sure `MKLROOT` is set (e.g., via `source /path/to/oneapi/setvars.sh`).

    === "macOS (Homebrew)"

        ```bash
        brew install openmpi hdf5-mpi fftw
        cp sample_config/make_mac_homebrew.inc src/make.inc
        ```

        Homebrew's `netcdf` may lack parallel I/O, so build `netcdf-c` manually with `CC=mpicc`:

        1. Download the source tarball from the [`netcdf-c` releases page](https://github.com/Unidata/netcdf-c/releases).
        2. Extract it, enter the folder, and build into a local `install_dir`:

            ```bash
            tar -xf netcdf-c-<version>.tar.gz
            cd netcdf-c-<version>
            mkdir install_dir
            ./configure CC=mpicc --prefix="$(pwd)/install_dir" \
              LIBS="-L/opt/homebrew/lib -lhdf5 -lz -lm -ldl -lcurl" \
              CFLAGS="-I/opt/homebrew/include"
            make -j4 && make install
            export NETCDF_DIR="$(pwd)/install_dir"
            ```

3. Compile inside `src/`:
   ```bash
   cd src
   make -j 4
   ```
   This produces the **`lelphc`** executable in `src/lelphc`.

4. Verify your build:
   ```bash
   ./lelphc --version
   ./lelphc --help
   ```

### Double-Precision Build (Optional)

LetzElPhC compiles in **single precision** by default. To build in **double precision**, uncomment the following line in `src/make.inc` before running `make` (run `make clean` first if you previously compiled in single precision):

```make
CFLAGS += -DCOMPILE_ELPH_DOUBLE
```

When using FFTW3, make sure the double-precision libraries (`-lfftw3`, and `-lfftw3_omp` / `-lfftw3_threads` for OpenMP) are linked in `FFTW3_LIB`. All sample configs already include them (Intel MKL provides them automatically via `-lmkl_rt`).

### `make.inc` Variables Reference

```make
CC                  := mpicc
# MPI C compiler wrapper (e.g., mpicc, mpiicx, mpiicc).

CFLAGS              := -O3
# Compiler optimization flags.

LD_FLAGS            :=
# Extra linker flags.

# **** Yambo <= 5.1.2 compatibility (Optional) ****
# CFLAGS            += -DYAMBO_LT_5_1

# **** OpenMP build (Optional, recommended) ****
# OPENMP_FLAGS      := -DELPH_OMP_PARALLEL_BUILD
# CFLAGS            += -fopenmp        # use -qopenmp for Intel
# LD_FLAGS          += -fopenmp        # use -qopenmp for Intel

# **** Double precision build (Optional) ****
# CFLAGS            += -DCOMPILE_ELPH_DOUBLE

# FFTW3 include and libs
FFTW_INC            := -I${FFTW3_DIR}/include
FFTW3_LIB           := -L${FFTW3_DIR}/lib -lfftw3_threads -lfftw3f -lfftw3f_omp -lfftw3_omp -lfftw3
# Single precision links -lfftw3f; double precision links -lfftw3.

# BLAS and LAPACK
BLAS_LIB            := -L${BLAS_LIB_DIR} -lopenblas
# Or separately: -L${BLAS_LIB_DIR} -lblas -L${LAPACK_LIB_DIR} -llapack

# NetCDF-C (parallel I/O required)
NETCDF_INC          := -I${NETCDF_DIR}/include
NETCDF_LIB          := -L${NETCDF_DIR}/lib -lnetcdf

# HDF5 (parallel)
HDF5_LIB            := -L${HDF5_DIR}/lib -lhdf5

# Extra
INC_DIRS            :=
LIBS                :=
```

!!! tip "Finding Library Paths Quickly"
    If **Yambo** is already built on the same machine, check `<yambo_dir>/config/report` for compatible NetCDF, HDF5, FFTW, and BLAS/LAPACK paths.

Once `lelphc` is compiled, head to the first tutorial: [Getting Started (Bulk Si)](../tutorials/electron_phonon.md).
