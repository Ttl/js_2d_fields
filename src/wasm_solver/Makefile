# Build the WebAssembly solver libraries for js_2d_fields.
#
#   make solver        -> solver.{js,wasm}        quasi-static FDM sparse solver
#   make eigen_solver  -> eigen_solver.{js,wasm}  full-wave FEM eigen / QEP solver
#   make fft           -> fft.{js,wasm}           real FFTs for the eye/transient simulation
#   make all           -> solver + eigen_solver + fft
#   make gmsh          -> gmsh.{js,wasm}          OCC-enabled 2D mesher (see README)
#
# Requirements: emscripten (emcc / emcmake on PATH). `make gmsh` additionally
# needs OpenCASCADE cross-compiled to WASM -- see README.md (OCCT_WASM below).
#
# Third-party sources are git submodules: eigen/, spectra/, gmsh/. Run
# `git submodule update --init` first.

EMCC ?= emcc

all: solver eigen_solver fft

# --- eigen patch --------------------------------------------------------------
# SparseLU out-of-memory robustness (see eigen.patch): upstream's storage
# expansion is not exception-safe (dangling pointer + stale size after a failed
# resize) and column_dfs ignores expansion failure, writing past the end of the
# factor arrays, an eigen_assert abort() that permanently poisons the WASM
# module when a large solve exhausts the 2 GB heap. The patch makes both fail
# softly (std::bad_alloc / factorization-failed), which the solver entry points
# already catch and report as a clean error code.
eigen-patch:
	cd eigen && (git apply --check ../eigen.patch 2>/dev/null && git apply ../eigen.patch \
	  && echo "applied eigen.patch" || echo "eigen.patch already applied / not applicable; skipping")

# --- quasi-static solver -----------------------------------------------------
solver: solver.js
solver.js: solver.cpp | eigen
	$(MAKE) eigen-patch
	$(EMCC) solver.cpp -I eigen -O3 -fwasm-exceptions \
	  -s WASM=1 -s EXPORT_ES6=1 -s ENVIRONMENT=web,node \
	  -s EXPORTED_FUNCTIONS='["_solve_sparse_multi","_malloc","_free"]' \
	  -s EXPORTED_RUNTIME_METHODS='["HEAP32","HEAPF64"]' \
	  -s ALLOW_MEMORY_GROWTH=1 -msimd128 -s STACK_SIZE=33554432 \
	  -o solver.js

# --- full-wave eigen solver --------------------------------------------------
# -fwasm-exceptions: C++ throws (Spectra invalid_argument, bad_alloc) must be
# catchable inside the entry points' try/catch — without it any throw abort()s
# and permanently poisons the module for the rest of the session.
# -fcx-limited-range: std::complex * and / inline as plain formulas instead of the
# NaN/Inf-recovering __muldc3 / __divdc3 calls. Complex LDLT / LU about 20 % faster.
eigen_solver: eigen_solver.js
eigen_solver.js: eigen_solver.cpp | eigen spectra
	$(MAKE) eigen-patch
	$(EMCC) eigen_solver.cpp -I eigen -I spectra/include -O3 -fwasm-exceptions -fcx-limited-range \
	  -s WASM=1 -s EXPORT_ES6=1 -s ENVIRONMENT=web,node \
	  -s EXPORTED_FUNCTIONS='["_solve_generalized_eigen_with_init","_dense_generalized_eigen","_solve_sparse_multi","_solve_complex_symmetric","_malloc","_free"]' \
	  -s EXPORTED_RUNTIME_METHODS='["HEAP32","HEAPF64"]' \
	  -s ALLOW_MEMORY_GROWTH=1 -msimd128 -s STACK_SIZE=33554432 \
	  -o eigen_solver.js

# --- real FFT (eye / transient simulation) ------------------------------------
# Eigen's unsupported FFT module, default kissfft backend (header-only).
fft: fft.js
fft.js: fft.cpp | eigen
	$(EMCC) fft.cpp -I eigen -O3 -fcx-limited-range \
	  -s WASM=1 -s EXPORT_ES6=1 -s ENVIRONMENT=web,worker,node \
	  -s EXPORTED_FUNCTIONS='["_irfft_batch","_rfft","_malloc","_free"]' \
	  -s EXPORTED_RUNTIME_METHODS='["HEAPF64"]' \
	  -s ALLOW_MEMORY_GROWTH=1 -msimd128 \
	  -o fft.js

# --- gmsh mesher (OCC-enabled) ----------------------------------------------
# gmsh.{js,wasm} is vendored (checked in) because rebuilding it needs OpenCASCADE
# cross-compiled to WASM. To rebuild from the gmsh submodule:
#
#   OCCT_WASM=/path/to/occt-wasm-install make gmsh
#
# This applies the size-trim patch, CMake-configures gmsh with OCC, compiles
# libgmsh.a, then links + dead-strips via link-occ-wasm.sh. See README.md for
# building the OCCT WASM prerequisite.

OCCT_WASM  ?= /tmp/occt-wasm-install
GMSH_BUILD := gmsh/build-wasm-occ

gmsh-patch:
	cd gmsh && (git apply --check ../gmsh.patch 2>/dev/null && git apply ../gmsh.patch \
	  && echo "applied gmsh.patch" || echo "gmsh.patch already applied / not applicable; skipping")

# Compiled and linked with native wasm exceptions (-fwasm-exceptions) at -O2. The
# JS exception handling that emscripten uses by default routes every call from a
# function with a landing pad through a JS trampoline, which was about a third of
# a mesh build's time in the OCC kernel. OCCT must be built with the same flags.
gmsh-configure: gmsh-patch
	mkdir -p $(GMSH_BUILD)
	cd $(GMSH_BUILD) && emcmake cmake .. \
	  -DCMAKE_BUILD_TYPE=Release \
	  -DCMAKE_CXX_FLAGS="-fwasm-exceptions" -DCMAKE_C_FLAGS="-fwasm-exceptions" \
	  -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG" -DCMAKE_C_FLAGS_RELEASE="-O2 -DNDEBUG" \
	  -DENABLE_BUILD_LIB=ON -DENABLE_BUILD_SHARED=OFF -DENABLE_BUILD_DYNAMIC=OFF \
	  -DENABLE_OCC=ON -DOCC_STATIC=ON \
	  -DCMAKE_FIND_ROOT_PATH=$(OCCT_WASM) \
	  -DCMAKE_FIND_ROOT_PATH_MODE_INCLUDE=BOTH \
	  -DCMAKE_FIND_ROOT_PATH_MODE_LIBRARY=BOTH \
	  -DENABLE_FLTK=OFF -DENABLE_OPENGL=OFF -DENABLE_OCC_CAF=OFF -DENABLE_CAIRO=OFF \
	  -DENABLE_MPEG_ENCODE=OFF -DENABLE_OPENMP=OFF -DENABLE_NETGEN=OFF -DENABLE_HXT=OFF \
	  -DENABLE_DOMHEX=OFF -DENABLE_NII2MESH=OFF -DENABLE_BAMG=OFF -DENABLE_BLOSSOM=OFF \
	  -DENABLE_QUADTRI=OFF -DENABLE_METIS=OFF -DENABLE_PARSER=OFF -DENABLE_PLUGINS=OFF \
	  -DENABLE_ONELAB=OFF -DENABLE_ONELAB_METAMODEL=OFF -DENABLE_GETDP=OFF -DENABLE_KBIPACK=OFF \
	  -DENABLE_GMP=OFF -DENABLE_DINTEGRATION=OFF -DENABLE_TINYXML2=OFF -DENABLE_PRO=OFF \
	  -DENABLE_TESTS=OFF -DENABLE_GMM=OFF -DENABLE_OPTHOM=OFF -DENABLE_UNTANGLE=OFF \
	  -DENABLE_ALGLIB=OFF -DENABLE_WINSLOWUNTANGLER=OFF -DENABLE_VOROPP=OFF

gmsh-lib: gmsh-configure
	cd $(GMSH_BUILD) && emmake make -j$$(nproc) lib

gmsh: gmsh-lib
	OCCT_WASM=$(OCCT_WASM) ./link-occ-wasm.sh
	cp $(GMSH_BUILD)/gmsh.js $(GMSH_BUILD)/gmsh.wasm .

clean:
	rm -f solver.js solver.wasm eigen_solver.js eigen_solver.wasm fft.js fft.wasm

.PHONY: all solver eigen_solver fft gmsh gmsh-patch gmsh-configure gmsh-lib clean
