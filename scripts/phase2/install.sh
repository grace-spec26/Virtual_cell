#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
die() { echo "$*" >&2; exit 1; }
case "${1:-}" in
    env|sources|lm|odecell|chain|configure-lammps|lammps|btree|btree-guard|all) ;;
    *) die "Usage: bash $0 {env|sources|lm|odecell|chain|configure-lammps|lammps|btree|btree-guard|all}" ;;
esac
WCM_HOME=${WCM_HOME:-/root/gpufree-data/wcm-phase2}
[[ "$WCM_HOME" =~ ^/[a-zA-Z0-9_/-]+$ && "$WCM_HOME" == */?*/?* && "$(realpath -m "$WCM_HOME")" == "$WCM_HOME" ]] ||
    die "WCM_HOME must be a dedicated absolute path without dots, spaces or symlinks"
[[ $(uname -sm) == 'Linux x86_64' ]] || die 'Requires Linux x86_64'
[[ -d $(dirname "$WCM_HOME") ]] || die "Check the data mount above WCM_HOME"
source "$here/activate.sh"
cd "$(dirname "$WCM_HOME")"
mkdir -p "$WCM_HOME"/{tmp,cache,build,src,dna,native}
cd "$WCM_HOME"
prefix=$WCM_HOME/env
src=$WCM_HOME/src
lmp=$src/lammps
bt=$src/btree_chromo_gpu
native=$WCM_HOME/native
jobs=${JOBS:-8}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || die 'JOBS must be a positive integer'
prepare_env() {
    local conda=${CONDA_EXE:-/opt/conda/bin/conda}
    [[ -x "$conda" ]] || die 'Set CONDA_EXE to the Conda executable'
    if [[ -e "$prefix" ]]; then
        [[ -x "$prefix/bin/python" ]] && cmp -s "$here/conda.txt" "$prefix/.phase2-spec" ||
            die "Unrecognized or changed environment at $prefix. Use a fresh WCM_HOME."
        return
    fi
    "$conda" create --quiet -yp "$prefix" --solver libmamba --override-channels -c conda-forge \
        --no-default-packages --file "$here/conda.txt"
    cp "$here/conda.txt" "$prefix/.phase2-spec"
}
checkout() {
    local repo=$1 rev=$2 dir=$src/${1##*/}
    if [[ ! -d "$dir" ]]; then
        git init -q "$dir"
        git -C "$dir" remote add origin "https://github.com/$repo.git"
    fi
    [[ -d "$dir/.git" ]] || die "Expected a dedicated Git checkout in $dir"
    [[ $(git -C "$dir" remote get-url origin) == "https://github.com/$repo.git" ]] || die "Unexpected source $dir"
    if ! git -C "$dir" rev-parse --verify -q HEAD >/dev/null; then
        if [[ "$dir" == "$lmp" ]]; then
            git -C "$dir" config remote.origin.promisor true
            git -C "$dir" config remote.origin.partialclonefilter blob:none
            git -C "$dir" sparse-checkout init --cone
            git -C "$dir" sparse-checkout set cmake src lib/kokkos lib/fmt lib/colvars lib/gpu lib/poems tools
            git -C "$dir" fetch --filter=blob:none --depth 1 origin "$rev"
        else
            git -C "$dir" fetch --depth 1 origin "$rev"
        fi
        git -C "$dir" checkout -q --detach FETCH_HEAD
    fi
    [[ $(git -C "$dir" rev-parse HEAD) == "$rev" ]] || die "Unexpected revision in $dir"
}
sources() {
    checkout Luthey-Schulten-Lab/Lattice_Microbes bc58524c2d76c1b84313672b72b140f7f40b7819
    checkout Luthey-Schulten-Lab/odecell b19413f2f8c1a88d1fe619e09ad9beb7953ccb96
    checkout Luthey-Schulten-Lab/sc_chain_generation 501a0679f8ab5d0f61f9cda1522b3efbf1800266
    checkout Luthey-Schulten-Lab/btree_chromo_gpu fbc6f01b10a2c169e439c541f71e5b2a413fd0c9
    checkout lammps/lammps a74500f416382b2b21334baa6f1e7266b1df880a
}
lm() {
    # Resolve CUDA symbols on lmcore and keep both SWIG targets on the _lm Python ABI.
    cmake -S "$src/Lattice_Microbes/src" -B build/lm -DCMAKE_INSTALL_PREFIX="$prefix" \
        -DPYTHON_EXECUTABLE="$prefix/bin/python" -DOPT_CUDA=ON -DOPT_PYTHON=ON -DOPT_VMD=OFF \
        -DMPD_GLOBAL_R_MATRIX=ON -DMPD_GLOBAL_T_MATRIX=ON \
        '-DCMAKE_SWIG_FLAGS=-interface;_lm' -DCMAKE_CUDA_RESOLVE_DEVICE_SYMBOLS=ON \
        -DCUDA_ARCHITECTURES=89 -DCMAKE_CUDA_ARCHITECTURES=89
    (cd build/lm && cmake --build . --parallel "$jobs" && cmake --install .)
    python -c 'from lm import GillespieDSolver, IntMpdRdmeSolver; from jLM.Solvers import makeSolver'
}
odecell() {
    python -c 'import lm'
    # Regenerate the pre-3.10 extension in a build copy, preserving the checkout.
    mkdir -p build/odecell
    git -C "$src/odecell" archive HEAD | tar -xf - -C build/odecell
    (cd build/odecell && cython -3 odecell/paropt.pyx && python -m pip install --no-deps --no-build-isolation .)
    python -c 'from odecell import modelbuilder, solver'
}
chain() {
    make -C "$src/sc_chain_generation/src" FC="$prefix/bin/x86_64-conda-linux-gnu-gfortran" gen_sc_chain
    mkdir -p dna/sc_chain_generation/fortran
    ln -sfn "$src/sc_chain_generation/src/gen_sc_chain" dna/sc_chain_generation/fortran/gen_sc_chain
}
configure_lammps() {
    local additions=$bt/LAMMPS_src_additions
    # Preserve timestamps for unchanged extensions so Ninja can resume interrupted builds.
    install -C -m 644 "$additions"/angle_polytorsion{,end}.{cpp,h} "$lmp/src/"
    install -C -m 644 "$additions"/*_omp.{cpp,h} "$lmp/src/OPENMP/"
    install -C -m 644 "$additions"/OPENMP.cmake "$lmp/cmake/Modules/Packages/"
    install -C -m 644 "$additions"/fix_brownian_kokkos.{cpp,h} "$additions/fix_addforce_kokkos.h" "$lmp/src/KOKKOS/"
    # Apply to the pristine extension on every configure, including incremental builds.
    patch --batch -F 0 -o build/fix_addforce_kokkos.cpp "$additions/fix_addforce_kokkos.cpp" \
        < "$here/addforce-region.patch"
    install -C -m 644 build/fix_addforce_kokkos.cpp "$lmp/src/KOKKOS/"
    cmake -S "$lmp/cmake" -B build/lammps -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$native" \
        -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_CXX_COMPILER="$lmp/lib/kokkos/bin/nvcc_wrapper" \
        -DKokkos_ARCH_ADA89=ON -DKokkos_ENABLE_CUDA=ON -DKokkos_ENABLE_OPENMP=ON \
        -DPKG_KOKKOS=ON -DBUILD_MPI=ON -DBUILD_OMP=ON -DBUILD_SHARED_LIBS=ON \
        -DPKG_OPENMP=ON -DPKG_MOLECULE=ON -DPKG_ASPHERE=ON -DPKG_BROWNIAN=ON \
        -DPKG_RIGID=ON -DPKG_CG-DNA=ON -DPKG_EXTRA-MOLECULE=ON -DPKG_EXTRA-PAIR=ON
}
lammps() {
    configure_lammps
    cmake --build build/lammps --parallel "$jobs"
    # The sparse checkout omits documentation and examples needed by "cmake --install".
    mkdir -p "$native/bin" "$native/lib"
    cp -a build/lammps/liblammps.so* "$native/lib/"
    install -m 755 build/lammps/lmp "$native/bin/lmp"
    ln -sfn lmp "$native/bin/lammps"
}
btree() {
    [[ -e "$native/lib/liblammps.so" ]] || die 'Build LAMMPS first'
    local build=$WCM_HOME/build
    if [[ ${1:-} == btree-guard ]]; then
        [[ $(git -C "$bt" rev-parse HEAD) == fbc6f01b10a2c169e439c541f71e5b2a413fd0c9 ]] ||
            die 'Expected the pinned btree checkout'
        build=$(mktemp -d "$build/fork-guard-XXXXXXXX")
        echo "Isolated build: $build"
    fi
    local driver=$build/btree-src
    mkdir -p "$driver"
    git -C "$bt" archive HEAD Makefile include src | tar -xf - -C "$driver"
    patch --batch -F 0 -d "$driver" -p1 < "$here/btree-finalize.patch"
    patch --batch -F 0 -d "$driver" -p1 < "$here/btree-angles.patch"
    if [[ ${1:-} == btree-guard ]]; then
        cp "$here/fork_anchor_guard.hpp" "$driver/include/"
        patch --batch -F 0 -d "$driver" -p1 < "$here/btree-fork-anchor.patch"
    fi
    # Check both unreplicated and 576 s topologies before rebuilding the driver.
    g++ -std=c++17 -O2 -I"$driver/include" "$driver/src/btree.cpp" \
        "$here/check_btree_angles.cpp" -o "$build/check_btree_angles"
    "$build/check_btree_angles"
    make -B -C "$driver" -j "$jobs" BUILD="$build/btree" CXX=g++ CXXFLAGS='-O2 -std=c++17' \
        INCLUDE="-Iinclude -I$prefix/include -I$lmp/src" \
        LDFLAGS="-L$native/lib -L$prefix/lib -llammps -lmpi -lfmt -pthread"
    if [[ ${1:-} == btree-guard ]]; then
        local obj=$build/btree/objects/src
        g++ -std=c++17 -O2 -I"$driver/include" "$here/check_fork_anchors.cpp" \
            "$obj"/{LAMMPS_sys,angle_array,atom_array,binding_region,bond_array,boundary_surface,btree,ellipsoid_array,intra_step_distribution,loop,loop_topology,vec_quat_manipulator}.o \
            -o "$build/check_fork_anchors"
        "$build/check_fork_anchors" "$root/input_data/in_BD_lengths_LAMMPS_test.txt"
        echo "Isolated driver: $build/btree/apps/btree_chromo"
        return
    fi
    mkdir -p dna/btree_chromo
    ln -sfn "$WCM_HOME/build/btree" dna/btree_chromo/build
    ln -sfn "$bt/LAMMPS_DNA_model_kk" dna/btree_chromo/LAMMPS_DNA_model_kk
}
case "$1" in
    env) prepare_env; exit ;;
    sources) sources; exit ;;
    all) prepare_env; sources ;;
esac
[[ -x "$prefix/bin/python" && -f "$prefix/.phase2-spec" ]] || die 'Run the env stage first'
case "$1" in
    all)
        python "$root/analysis/morphology/preflight.py" --host
        chain
        lm
        odecell
        lammps
        btree
        python "$root/analysis/morphology/preflight.py"
        ;;
    btree-guard) btree "$1" ;;
    configure-lammps) configure_lammps ;;
    *) "$1" ;;
esac
