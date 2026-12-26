#include "DataSubset.h"
#include <ManiVaultStudio/StreamedPointData.h>

#include <unordered_set>

void DataSubset::updateFloodFill(mv::Dataset<Points> floodFillDataset, const int numPoints, std::vector<int>& floodIndices, std::vector<int>& waveNumbers, std::vector<bool>& isFloodIndex)
{   // for 2D data
    if (!floodFillDataset.isValid())
    {
        qDebug() << "WARNING: floodFillDataset is not valid";
        return;
    }
    // TO DO: only keep either bool or int for isFloodIndex
  
    processFloodFillDataset(floodFillDataset, floodIndices, waveNumbers); // updates floodIndices and waveNumbers

    updateIsFloodIndex(numPoints, floodIndices, isFloodIndex);// updates isFloodIndex

}

void DataSubset::updateFloodFill(mv::Dataset<Points> floodFillDataset, const int numPoints, const std::vector<int>& onSliceIndices, std::vector<int>& floodIndices, std::vector<int>& waveNumbers, std::vector<bool>& isFloodIndex, std::vector<bool>& isFloodOnSlice, std::vector<int>& onSliceFloodIndices)
{   // for 3D data
    if (!floodFillDataset.isValid())
    {
        qDebug() << "WARNING: floodFillDataset is not valid";
        return;
    }

    // TO DO: only keep either bool or int for isFloodIndex and isFloodOnSlice

    processFloodFillDataset(floodFillDataset, floodIndices, waveNumbers); // updates floodIndices and waveNumbers

    updateIsFloodIndex(numPoints, floodIndices, isFloodIndex);// updates isFloodIndex

    updateFloodFillOnSlice(isFloodIndex, floodIndices, onSliceIndices, isFloodOnSlice, onSliceFloodIndices);// updates slice subset for 3D data

}

void DataSubset::processFloodFillDataset(mv::Dataset<Points> floodFillDataset, std::vector<int>& floodIndices, std::vector<int>& waveNumbers)
{
    // get flood fill nodes from the core
    std::vector<float> floodNodesWave(floodFillDataset->getNumPoints());
    mv::streamed_point_data::copyColumn(floodFillDataset, floodNodesWave, 0);

    // process the selected flood-fill 
    floodIndices.clear();
    waveNumbers.clear();
    int tempWave = 0;

    for (int i = 0; i < floodNodesWave.size(); ++i) {
        float node = floodNodesWave[i];
        if (node == -1.0f) {
            tempWave += 1;
        }
        else {
            floodIndices.push_back(static_cast<int>(node));
            waveNumbers.push_back(tempWave);
        }
    }

    if (waveNumbers.empty())
        return;

    const int maxWaveNumber = waveNumbers.back();

    for (int i = 0; i < waveNumbers.size(); ++i) {
        waveNumbers[i] = maxWaveNumber + 1 - waveNumbers[i];
    }
}

void DataSubset::updateIsFloodIndex(const int numPoints, const std::vector<int>& floodIndices, std::vector<bool>& isFloodIndex)
{
    // must be put after orderSpatially() and before computeSubsetData()
    isFloodIndex.clear();
    isFloodIndex.resize(numPoints, false);
    for (int idx : floodIndices) {
        if (idx < isFloodIndex.size()) {
            isFloodIndex[idx] = true;
        }
        else {
            qDebug() << "DataSubset::updateIsFloodIndex(): idx out of range: " << idx;
            qWarning() << "ERROR: allFloodNodesIndices might do not match active dataset."; // TODO: tie floodfill data to specific datasets
            return;
        }
    }
}

void DataSubset::updateFloodFillOnSlice(const std::vector<bool>& isFloodIndex, const std::vector<int>& floodIndices, const std::vector<int>& onSliceIndices, std::vector<bool>& isFloodOnSlice, std::vector<int>& onSliceFloodIndices)
{
    
    isFloodOnSlice.assign(onSliceIndices.size(), false);
    std::unordered_set<int> sliceIndices;
    sliceIndices.reserve(onSliceIndices.size());
    for (std::size_t i = 0; i < onSliceIndices.size(); ++i) {
        const int index = onSliceIndices[i];
        if (index >= 0 && static_cast<std::size_t>(index) < isFloodIndex.size()) {
            isFloodOnSlice[i] = isFloodIndex[index];
            sliceIndices.insert(index);
        }
    }

    onSliceFloodIndices.clear();
    for (int index : floodIndices) {
        if (sliceIndices.count(index))
            onSliceFloodIndices.push_back(index);
    }
}

void DataSubset::updateSelectedData(mv::Dataset<Points> positionDataset, mv::Dataset<Points> selection, std::vector<int>& floodIndices, std::vector<int>& waveNumbers, std::vector<bool>& isFloodIndex)
{   // for 2D data
    std::vector<bool> selected;
    positionDataset->selectedLocalIndices(selection->indices, selected);

    floodIndices.assign(selection->indices.begin(), selection->indices.end());
    waveNumbers.assign(floodIndices.size(), 1);
    selected.resize(positionDataset->getNumPoints(), false);
    isFloodIndex = std::move(selected);
}

void DataSubset::updateSelectedData(mv::Dataset<Points> positionDataset, mv::Dataset<Points> selection, const std::vector<int>& onSliceIndices, std::vector<int>& floodIndices, std::vector<int>& waveNumbers, std::vector<bool>& isFloodIndex, std::vector<bool>& isFloodOnSlice, std::vector<int>& onSliceFloodIndices)
{   // for 3D data
    updateSelectedData(positionDataset, selection, floodIndices, waveNumbers, isFloodIndex);
    updateFloodFillOnSlice(isFloodIndex, floodIndices, onSliceIndices, isFloodOnSlice, onSliceFloodIndices);
}

void DataSubset::computeSubsetData(const DataMatrix& dataMatrix, const std::vector<int>& indices, DataMatrix& subsetDataMatrix)
{
    const auto rows = static_cast<Eigen::Index>(indices.size());
    const auto cols = dataMatrix.cols();
    subsetDataMatrix.resize(rows, cols);

#pragma omp parallel for
    for (Eigen::Index i = 0; i < rows; ++i)
    {
        int index = indices[i];
        if (index >= 0 && index < dataMatrix.rows())
            subsetDataMatrix.row(i) = dataMatrix.row(index);
        else
            subsetDataMatrix.row(i).setZero();
    }
}

void DataSubset::computeSubsetDataAvgExpr(const DataMatrix& dataMatrix, const std::vector<QString>& clusterNames, const std::unordered_map<QString, int>& clusterToRowMap, DataMatrix& subsetDataMatrix)
{
    const auto numRows = static_cast<std::uint64_t>(clusterNames.size());
    const auto numColumns = static_cast<std::uint64_t>(dataMatrix.cols());

    subsetDataMatrix.resize(static_cast<Eigen::Index>(numRows), static_cast<Eigen::Index>(numColumns));

    // Resolve QString lookups once
    std::vector<std::uint64_t> sourceRows(numRows);

    for (std::uint64_t row = 0; row < numRows; ++row)
    {
        const auto it = clusterToRowMap.find(clusterNames[row]);

        if (it == clusterToRowMap.end() || it->second < 0 || it->second >= dataMatrix.rows())
        {
            qDebug() << "Error: clusterName" << clusterNames[row] << "not found in clusterToRowMap";

            sourceRows[row] = std::numeric_limits<std::uint64_t>::max();

            continue;
        }

        sourceRows[row] = static_cast<std::uint64_t>(it->second);
    }

    const auto numRowsInMatrix = static_cast<std::uint64_t>(dataMatrix.rows());

    // parallelize over columns
    const auto ompNumColumns = static_cast<std::int64_t>(numColumns);

#pragma omp parallel for schedule(static)
    for (std::int64_t column = 0; column < ompNumColumns; ++column)
    {
        const auto eigenColumn = static_cast<Eigen::Index>(column);

        const float* source = dataMatrix.col(eigenColumn).data();

        float* destination = subsetDataMatrix.col(eigenColumn).data();

        for (std::uint64_t row = 0; row < numRows; ++row)
        {
            const auto sourceRow = sourceRows[row];

            destination[row] = sourceRow < numRowsInMatrix ? source[sourceRow] : 0.0f;
        }
    }
}
