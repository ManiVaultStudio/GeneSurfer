
#include "CorrelationModeAction.h"
#include "src/GeneSurferPlugin.h"

using namespace mv::gui;

CorrelationModeAction::CorrelationModeAction(QObject* parent, const QString& title) :
    VerticalGroupAction(parent, title),
    _geneSurferPlugin(dynamic_cast<GeneSurferPlugin*>(parent->parent())),
    _diffAction(this, "Filter by diff"),
    //_moranAction(this, "Filter by Moran's I"),
    //_spatialCorrelationZAction(this, "Filter by Spatial Correlation Z"),
    //_spatialCorrelationYAction(this, "Filter by Spatial Correlation Y"),
    _rnaToATACCorrelationAction(this, "Filter by corr with an RNA gene"),
    _atacToRNACorrelationAction(this, "Filter by corr with an ATAC peak")
{
    setIcon(mv::util::StyledIcon("filter"));
    setToolTip("Feature filtering Mode");
    setConfigurationFlag(WidgetAction::ConfigurationFlag::ForceCollapsedInGroup);
    setLabelSizingType(LabelSizingType::Auto);

    addAction(&_diffAction);
    //addAction(&_moranAction);
    //addAction(&_spatialCorrelationZAction);
    //addAction(&_spatialCorrelationYAction);
    addAction(&_rnaToATACCorrelationAction);
    addAction(&_atacToRNACorrelationAction);

    _diffAction.setToolTip("Diff mode");
    _rnaToATACCorrelationAction.setToolTip("RNA to ATAC correlation mode");
    _atacToRNACorrelationAction.setToolTip("ATAC to RNA correlation mode");

    if (_geneSurferPlugin == nullptr)
        return;

    corrFilter::CorrFilter& corrFilter = _geneSurferPlugin->getCorrFilter();

    connect(&_diffAction, &TriggerAction::triggered, [this, &corrFilter]() {
        corrFilter.setFilterType(corrFilter::CorrFilterType::DIFF);
        _geneSurferPlugin->updateFilterLabel();
        _geneSurferPlugin->updateSelection();
        });

    /*connect(&_moranAction, &TriggerAction::triggered, [this, &corrFilter]() {
        corrFilter.setFilterType(corrFilter::CorrFilterType::MORAN);
        _geneSurferPlugin->updateFilterLabel();
        _geneSurferPlugin->updateSelection();
        });

    connect(&_spatialCorrelationZAction, &TriggerAction::triggered, [this, &corrFilter]() {
        corrFilter.setFilterType(corrFilter::CorrFilterType::SPATIALZ);
        _geneSurferPlugin->updateFilterLabel();
        _geneSurferPlugin->updateSelection();
        });

    connect(&_spatialCorrelationYAction, &TriggerAction::triggered, [this, &corrFilter]() {
        corrFilter.setFilterType(corrFilter::CorrFilterType::SPATIALY);
        _geneSurferPlugin->updateFilterLabel();
        _geneSurferPlugin->updateSelection();
        });*/

    connect(&_rnaToATACCorrelationAction, &TriggerAction::triggered, [this, &corrFilter]() {
        corrFilter.setFilterType(corrFilter::CorrFilterType::RNAtoATAC);
        _geneSurferPlugin->updateFilterLabel();
        _geneSurferPlugin->updateSelection();
        });

    connect(&_atacToRNACorrelationAction, &TriggerAction::triggered, [this, &corrFilter]() {
        corrFilter.setFilterType(corrFilter::CorrFilterType::ATACtoRNA);
        _geneSurferPlugin->updateFilterLabel();
        _geneSurferPlugin->updateSelection();
     });
   
}

void CorrelationModeAction::fromVariantMap(const QVariantMap& variantMap)
{
    VerticalGroupAction::fromVariantMap(variantMap);

    corrFilter::CorrFilter& corrFilter = _geneSurferPlugin->getCorrFilter();

    if (variantMap["FilterMode"] == "Diff")
        corrFilter.setFilterType(corrFilter::CorrFilterType::DIFF);
    /*else if (variantMap["FilterMode"] == "Moran")
        corrFilter.setFilterType(corrFilter::CorrFilterType::MORAN);
    else if (variantMap["FilterMode"] == "Spatial Z")
        corrFilter.setFilterType(corrFilter::CorrFilterType::SPATIALZ);
    else if (variantMap["FilterMode"] == "Spatial Y")
        corrFilter.setFilterType(corrFilter::CorrFilterType::SPATIALY);*/
    else if (variantMap["FilterMode"] == "RNA to ATAC")
        corrFilter.setFilterType(corrFilter::CorrFilterType::RNAtoATAC);
    else if (variantMap["FilterMode"] == "ATAC to RNA")
        corrFilter.setFilterType(corrFilter::CorrFilterType::ATACtoRNA);
    _geneSurferPlugin->updateFilterLabel();
}

QVariantMap CorrelationModeAction::toVariantMap() const
{
    auto variantMap = VerticalGroupAction::toVariantMap();

    corrFilter::CorrFilter& corrFilter = _geneSurferPlugin->getCorrFilter();

    variantMap.insert("FilterMode", corrFilter.getCorrFilterTypeAsString());

    return variantMap;
}
