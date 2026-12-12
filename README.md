# GeneSurfer

GeneSurfer is a ManiVault view used in the ATAC viewer workflow to explore ATAC peaks and associated RNA features across spatial point data. It supports point selection, section or cluster masks, and cross-modal feature filtering.

## How it works

Load a spatial point dataset for the locations and selections, then provide the mapped RNA and ATAC point datasets and the average-expression and cluster-label data used by the single-cell workflow. GeneSurfer uses the spatial selection and cluster labels to calculate feature summaries and show a ranked feature chart.

In **RNA to ATAC** mode, a mapped RNA gene is the seed used to rank correlated ATAC features. In **ATAC to RNA** mode, a mapped ATAC peak is used to rank correlated RNA features. The cross-modal modes use the mapped datasets named `Mapped RNA dataset` and `Mapped ATAC dataset` in the ManiVault session. The **Diff** mode filters features by their expression difference across the selected groups.

GeneSurfer works alongside [ATACViewPlugin](https://github.com/ManiVaultStudio/ATACViewPlugin), which projects selected ATAC or RNA components onto spatial points. Background on GeneSurfer's spatial transcriptomics methods is available in the [GeneSurfer paper](https://doi.org/10.1016/j.isci.2025.112713); example projects and data are available from the [OSF repository](https://osf.io/eg97r/) and its [project wiki](https://osf.io/eg97r/wiki/).

## Follow the implementation

- [`src/GeneSurferPlugin.cpp`](src/GeneSurferPlugin.cpp): spatial selections and cross-modal mapped-dataset workflow.
- [`src/Compute/CorrFilter.cpp`](src/Compute/CorrFilter.cpp): feature-difference and RNA/ATAC correlation calculations.
- [`src/Compute/DataMatrix.cpp`](src/Compute/DataMatrix.cpp): streamed point-data reads for analysis matrices.
- [`src/Compute/DataSubset.cpp`](src/Compute/DataSubset.cpp): flood-fill and spatial subset handling.
- [`src/Actions/SettingsAction.cpp`](src/Actions/SettingsAction.cpp): dataset and analysis controls.
- [`PluginInfo.json`](PluginInfo.json): ManiVault plugin metadata and declared dependency.
- [`CMakeLists.txt`](CMakeLists.txt): build and installation configuration.

## Build

Build with CMake 3.22 or newer in a ManiVault development environment with Qt 6 Widgets, WebEngineWidgets, OpenGL, and OpenGLWidgets, plus ManiVault Core, PointData, and ClusterData. The target uses C++20. OpenMP is used when available; Eigen and fastcluster sources are included in the repository.

```powershell
cmake -S . -B build -DManiVault_INSTALL_DIR="C:/Path/To/ManiVault"
cmake --build build --config Release
```

## Build and test

This repository does not currently configure an automated test target.

## License

GeneSurfer is distributed under the GNU Lesser General Public License, version 3. See [LICENSE.txt](LICENSE.txt).
