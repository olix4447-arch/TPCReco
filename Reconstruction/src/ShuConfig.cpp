////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 5: configuration (see ShuConfig.h)
////////////////////////////////////////////////////////////////////////////////
#include <set>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <type_traits>

#include <boost/property_tree/json_parser.hpp>

#include "TPCReco/ShuConfig.h"
#include "TPCReco/ResourcePath.h"
#include "TPCReco/colorText.h"

namespace shu {

namespace {

/// The single list of all parameters: JSON key <-> member. Used for reading, writing
/// and for the check of unknown keys, so the three can never disagree.
template <class Config, class Visitor>
void forEachParameter(Config & c, Visitor && visit){
  visit("denoising.thresholdNSigma", c.denoising.thresholdNSigma);
  visit("denoising.thresholdStatsFirstTimeBin", c.denoising.thresholdStatsFirstTimeBin);
  visit("denoising.islandFraction", c.denoising.islandFraction);

  visit("track2D.minimaNBins", c.track2D.minimaNBins);
  visit("track2D.minimaLineExtension", c.track2D.minimaLineExtension);
  visit("track2D.minimaGradientStartOffset", c.track2D.minimaGradientStartOffset);
  visit("track2D.minimaSmoothTimes", c.track2D.minimaSmoothTimes);
  visit("track2D.minimaGradientInit", c.track2D.minimaGradientInit);
  visit("track2D.endpointStep", c.track2D.endpointStep);
  visit("track2D.fitOption", c.track2D.fitOption);
  visit("track2D.fitDirectionX1", c.track2D.fitDirectionX1);
  visit("track2D.fitDirectionX2", c.track2D.fitDirectionX2);
  visit("track2D.failedFitValue", c.track2D.failedFitValue);
  visit("track2D.ditheringEnabled", c.track2D.ditheringEnabled);
  visit("track2D.ditherTimeFraction", c.track2D.ditherTimeFraction);
  visit("track2D.ditherStripWidth", c.track2D.ditherStripWidth);
  visit("track2D.ditherStripFraction", c.track2D.ditherStripFraction);

  visit("geometry3D.swapIfCarbonLonger", c.geometry3D.swapIfCarbonLonger);

  visit("hybrid.vertex3D", c.hybrid.vertex3D);
  visit("hybrid.seed2DFits", c.hybrid.seed2DFits);

  visit("random.seed", c.random.seed);
  visit("random.perEventSeed", c.random.perEventSeed);

  visit("trigger.beamTriggerYCenter", c.trigger.beamTriggerYCenter);
  visit("trigger.beamTriggerYWidth", c.trigger.beamTriggerYWidth);

  visit("tpcreco.dEdxFit", c.tpcreco.dEdxFit);
  visit("tpcreco.chargeRatio", c.tpcreco.chargeRatio);

  visit("output.writeShuTree", c.output.writeShuTree);
  visit("output.shuTreeName", c.output.shuTreeName);
  visit("output.trackTreeBranch", c.output.trackTreeBranch);
  visit("output.flushEvery", c.output.flushEvery);

  visit("visualization.roiFraction", c.visualization.roiFraction);
  visit("visualization.roiMarginX", c.visualization.roiMarginX);
  visit("visualization.roiMarginY", c.visualization.roiMarginY);
  visit("visualization.roiXFirst", c.visualization.roiXFirst);
  visit("visualization.roiXLast", c.visualization.roiXLast);
  visit("visualization.drawOption", c.visualization.drawOption);
  visit("visualization.develCanvas", c.visualization.develCanvas);

  visit("verbose", c.verbose);
}

/// full paths of all leaves of a ptree ("a.b.c")
void listLeaves(const boost::property_tree::ptree & aTree, const std::string & prefix,
                std::set<std::string> & leaves){
  for(const auto & item: aTree){
    const std::string path = prefix.empty() ? item.first : prefix+"."+item.first;
    if(item.second.empty()) leaves.insert(path);
    else listLeaves(item.second, path, leaves);
  }
}

/// a key is a comment if one of its path elements starts with "_"
bool isComment(const std::string & path){
  std::stringstream aStream(path);
  std::string element;
  while(std::getline(aStream, element, '.')) if(!element.empty() && element[0]=='_') return true;
  return false;
}

void validate(const ShuConfig & c){
  auto require = [](bool condition, const std::string & message){
    if(!condition) throw std::invalid_argument("shuAnalysis configuration: "+message);
  };
  require(c.denoising.thresholdStatsFirstTimeBin>=1, "denoising.thresholdStatsFirstTimeBin must be >= 1");
  require(c.denoising.islandFraction>=0, "denoising.islandFraction must be >= 0");
  require(c.track2D.minimaNBins>=2, "track2D.minimaNBins must be >= 2");
  require(c.track2D.minimaSmoothTimes>=0, "track2D.minimaSmoothTimes must be >= 0");
  require(c.track2D.minimaGradientInit=="min" || c.track2D.minimaGradientInit=="lowest",
          "track2D.minimaGradientInit must be \"min\" (original) or \"lowest\"");
  require(c.track2D.endpointStep>0, "track2D.endpointStep must be > 0");
  require(c.hybrid.vertex3D=="tpcreco" || c.hybrid.vertex3D=="shu", "hybrid.vertex3D must be \"tpcreco\" or \"shu\"");
  require(c.output.flushEvery>0, "output.flushEvery must be > 0");
}

} // anonymous namespace

////////////////////////////////////////////////////////////////////////////////
ShuConfig ShuConfig::fromPtree(const boost::property_tree::ptree & aTree){

  ShuConfig aConfig;
  std::set<std::string> knownKeys;
  forEachParameter(aConfig, [&aTree, &knownKeys](const char * key, auto & value){
    using T = std::decay_t<decltype(value)>;
    knownKeys.insert(key);
    auto node = aTree.get_child_optional(key);
    if(!node) return;
    auto converted = node->get_value_optional<T>();
    if(!converted) throw std::invalid_argument(std::string("shuAnalysis configuration: wrong value of ")+key+
                                               ": \""+node->data()+"\"");
    value = *converted;
  });
  std::set<std::string> leaves;
  listLeaves(aTree, "", leaves);
  for(const auto & aLeaf: leaves){
    if(knownKeys.count(aLeaf) || isComment(aLeaf)) continue;
    std::cout<<KRED<<"shuAnalysis configuration: unknown key "<<RST<<aLeaf<<KRED<<" ignored"<<RST<<std::endl;
  }
  validate(aConfig);
  return aConfig;
}
////////////////////////////////////////////////////////////////////////////////
ShuConfig ShuConfig::fromJsonFile(const std::string & fileName){

  if(fileName.empty()) return ShuConfig();
  const std::string filePath = ResourcePath::resolve(fileName);
  boost::property_tree::ptree aTree;
  try {
    boost::property_tree::read_json(filePath, aTree);
  }
  catch(const std::exception & e){
    throw std::invalid_argument("shuAnalysis configuration file "+filePath+" not read: "+e.what());
  }
  std::cout<<KBLU<<"shuAnalysis configuration file: "<<RST<<filePath<<std::endl;
  return fromPtree(aTree);
}
////////////////////////////////////////////////////////////////////////////////
boost::property_tree::ptree ShuConfig::toPtree() const {

  boost::property_tree::ptree aTree;
  forEachParameter(*this, [&aTree](const char * key, const auto & value){ aTree.put(key, value); });
  return aTree;
}
////////////////////////////////////////////////////////////////////////////////
void ShuConfig::print(std::ostream & out) const {
  boost::property_tree::write_json(out, toPtree(), true);
}

} // namespace shu
