# Running Modernized Sorption API Tests in `xgems`

This guide explains how to run the Python sorption API test suite (`test_sorption_api.py`) from the command line in the `xgems` Conda environment.

## Test Assets

`test_sorption_api.py` uses the two self-contained GEMS3K filesets stored under `gems3k/`:

- `gems3k/AluSioMSA-Gibbsite-dat/Gibbsite-dat.lst`  
  Single-surface-type 3-layer (`3` / TLM) + SACT (`C`) Gibbsite system (`AluSiOMSA:G:Gibbsite:1:0:1:20:0:`, exported at `T = 293.15 K`, `P = 100000 Pa`).
- `gems3k/ClaySorp-Mont2tlNi01-dat/Mont2tlNi01-dat.lst`  
  Mixed two-surface-type Montmorillonite-Ni system (`ClaySorp:G:Mont2tlNi01:0:0:1:25:0:`, exported at `T = 298.15 K`, `P = 100000 Pa`) combining a planar permanent-charge NEM surface (`ist = 0`, EIL `'N'`) and an amphoteric 3-layer edge surface (`ist = 1`, EIL `'T'`).

## 1. Activate the `xgems` Environment

```zsh
conda activate xgems
```

If using Miniforge without shell initialization:

```zsh
export PATH="/opt/homebrew/Caskroom/miniforge/base/envs/xgems/bin:$PATH"
```

Verify that Python imports the freshly installed `xgems` package:

```zsh
python -c "import xgems; print(xgems.__file__)"
```

## 2. Run `test_sorption_api.py` Directly

From `/Users/kulik/git_eil_scm/xgems/tests`:

```zsh
cd /Users/kulik/git_eil_scm/xgems/tests
python -m unittest -v test_sorption_api
```

Or run the script directly:

```zsh
cd /Users/kulik/git_eil_scm/xgems/tests
python test_sorption_api.py -v
```

To run only one of the two test cases:

```zsh
cd /Users/kulik/git_eil_scm/xgems/tests
python -m unittest -v test_sorption_api.TestModernizedSorptionAPI.test_alusio_gibbsite_system
python -m unittest -v test_sorption_api.TestModernizedSorptionAPI.test_claysorp_mont2tl_system
```

Both tests exercise:
- `xgems.ChemicalEngine` (index-based C++/pybind11 API) and `xgems.ChemicalEngineDicts` (Python dict/map API)
- Equilibrium calculation and printout (`pH`, `IC`, `G`, `ez`, surface charges, potentials `Psi_A/B/C/D/Z`, layer thicknesses, `lnGam`/`lnSACT`/`lnExpF`/`lnCoul`, site occupancies)
- Cross-checks between `ChemicalEngine` and `ChemicalEngineDicts`
- Sorption input parameter setters followed by `reequilibrate()`

## 3. Run via CTest

Run only the sorption API test through CTest with full output:

```zsh
ctest --test-dir /Users/kulik/git_eil_scm/xgems/build -R test_sorption_api --output-on-failure -V
```

Run the full `xgems` test suite (`test_systems` and `test_sorption_api`):

```zsh
ctest --test-dir /Users/kulik/git_eil_scm/xgems/build --output-on-failure -V
```

## 4. Note After Editing Tests, C++ Bindings, or Stubs

`tests/CMakeLists.txt` copies `test_sorption_api.py`, `test_systems.py`, and `gems3k/` into `build/tests/` during **CMake configure**, and `python/src/xgems/CMakeLists.txt` stages `PyxGEMS.pyi` at configure time. Whenever you edit files under `tests/` or `python/src/xgems/`, reconfigure before running `ctest` or rebuilding:

```zsh
cmake /Users/kulik/git_eil_scm/xgems -B /Users/kulik/git_eil_scm/xgems/build
cmake --build /Users/kulik/git_eil_scm/xgems/build -j8
cmake --install /Users/kulik/git_eil_scm/xgems/build
```
