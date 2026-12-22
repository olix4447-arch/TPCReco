////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 1: denoising and 2D clustering (see ShuDenoising.h)
////////////////////////////////////////////////////////////////////////////////
#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>

#include <TH1D.h>

#include "TPCReco/ShuDenoising.h"

namespace shu {

////////////////////////////////////////////////////////////////////////////////
std::string uniqueProjectionName(const char * tag){
  static std::atomic<unsigned long> counter{0};
  return std::string("shu_")+tag+"_"+std::to_string(counter++);
}
////////////////////////////////////////////////////////////////////////////////
void applyThreshold(TH2D & hist, const DenoisingConfig & aConfig){

  const int firstTimeBin = aConfig.thresholdStatsFirstTimeBin; // original: 11
  double sum = 0.0;        // Sum of the bin contents
  double count = 0.0;      // Count of bins that meet the condition

  // mean of the bins with time bin >= firstTimeBin (all strips, signal included)
  for(int xBin=firstTimeBin; xBin<=hist.GetNbinsX(); ++xBin){
    for(int yBin=1; yBin<=hist.GetNbinsY(); ++yBin){
      double binContent = hist.GetBinContent(xBin, yBin);
      sum += binContent;
      count++;
    }
  }
  double mean = (count > 0) ? (sum / count) : 0.0;

  // sample standard deviation of the same bins
  double sumSq = 0.0;
  for(int xBin=firstTimeBin; xBin<=hist.GetNbinsX(); ++xBin){
    for(int yBin=1; yBin<=hist.GetNbinsY(); ++yBin){
      double binContent = hist.GetBinContent(xBin, yBin);
      if(count > 0){
        sumSq += (binContent - mean) * (binContent - mean);
      }
    }
  }
  double sigma = (count > 1) ? std::sqrt(sumSq / (count - 1)) : 0.0;
  double threshold = mean + aConfig.thresholdNSigma * sigma;   // original: mean + 2.8*sigma

  // bins below the threshold are set to zero (all time bins)
  for(int xBin=1; xBin<=hist.GetNbinsX(); ++xBin){
    for(int yBin=1; yBin<=hist.GetNbinsY(); ++yBin){
      double binContent = hist.GetBinContent(xBin, yBin);
      if(binContent < threshold){
        hist.SetBinContent(xBin, yBin, 0);
      }
    }
  }
}
////////////////////////////////////////////////////////////////////////////////
void findIsland(TH2D & hist, int x, int y, double threshold, std::vector<std::pair<int,int> > & island){

  // Explicit-stack version of the recursive flood fill of the original:
  //   if(content(x,y)<=threshold) return; add (x,y); set (x,y) to -1;
  //   visit (x-1,y) if x>0, (x,y-1) if y>0, (x+1,y) if x<NbinsX-1, (x,y+1) if y<NbinsY-1.
  // The same neighbour conditions are used. The bins found do not depend on the visiting order:
  // a bin is taken when it is reachable from the seed through bins above the threshold.
  const int nBinsX = hist.GetNbinsX();
  const int nBinsY = hist.GetNbinsY();
  std::vector<std::pair<int,int> > toVisit{{x, y}};
  while(!toVisit.empty()){
    const int cx = toVisit.back().first;
    const int cy = toVisit.back().second;
    toVisit.pop_back();
    // Check if bin already visited (visited bins are -1) or below the threshold
    if(hist.GetBinContent(cx, cy) <= threshold) continue;
    island.push_back({cx, cy});
    hist.SetBinContent(cx, cy, -1);
    // pushed in reverse order: visited in the order of the original recursion
    if(cy < nBinsY-1) toVisit.push_back({cx, cy+1});
    if(cx < nBinsX-1) toVisit.push_back({cx+1, cy});
    if(cy > 0) toVisit.push_back({cx, cy-1});
    if(cx > 0) toVisit.push_back({cx-1, cy});
  }
}
////////////////////////////////////////////////////////////////////////////////
int removeSmallIslands(TH2D & hist, double fraction){

  double max = hist.GetMaximum();
  double threshold = fraction*max;  // original: 0.08*max

  std::vector<std::vector<std::pair<int, int> > > islands;
  for(int x=1; x<hist.GetNbinsX()+1; x++){
    for(int y=1; y<hist.GetNbinsY()+1; y++){
      if(hist.GetBinContent(x, y) > threshold){
        std::vector<std::pair<int, int> > island;
        findIsland(hist, x, y, threshold, island);
        if(!island.empty()) islands.push_back(island);
      }
    }
  }
  if(islands.empty()) return -100;  // "CAUGHT NO ISLANDS" in the original

  // Sort islands by size and keep the largest one (std::sort as in the original: the same
  // choice among islands of equal size)
  std::sort(islands.begin(), islands.end(), [](const auto& a, const auto& b){
    return a.size() < b.size();
  });
  if(islands.size() > 1) islands.erase(islands.begin(), islands.end()-1);

  // Clear bins not in the largest island. The original searched the island for every bin;
  // a lookup table gives the same set of bins (and the same SetBinContent() calls).
  const int nBinsX = hist.GetNbinsX();
  const int nBinsY = hist.GetNbinsY();
  std::vector<char> inLargestIsland((nBinsX+2)*(nBinsY+2), 0);
  for(const auto & p: islands[0]) inLargestIsland.at(p.first*(nBinsY+2)+p.second) = 1;
  for(int x=1; x<nBinsX+1; x++){
    for(int y=1; y<nBinsY+1; y++){
      if(!inLargestIsland[x*(nBinsY+2)+y]) hist.SetBinContent(x, y, 0);
    }
  }
  return 0;
}
////////////////////////////////////////////////////////////////////////////////
void applyMask(TH2D & hist, const TH2D & mask){

  for(int x=1; x<hist.GetNbinsX()+1; x++){
    for(int y=1; y<hist.GetNbinsY()+1; y++){
      double maskVal = mask.GetBinContent(x, y);
      if(maskVal == -1){
        // Keep original bin value
      } else {
        hist.SetBinContent(x, y, 0);
      }
    }
  }
}
////////////////////////////////////////////////////////////////////////////////
DenoisingResult processHistograms(PlaneHistos & histos, const DenoisingConfig & aConfig){

  NoAddDirectoryScope noDirectory;
  DenoisingResult aResult;

  for(auto & hist: histos) applyThreshold(*hist, aConfig);

  // copies of the thresholded histograms ("norm" in the original)
  for(size_t iPlane=0; iPlane<histos.size(); ++iPlane){
    aResult.clean[iPlane] = std::make_shared<TH2D>(*histos[iPlane]);
  }
  // largest island of each plane -> mask -> applied to the copy
  for(size_t iPlane=0; iPlane<histos.size(); ++iPlane){
    int status = removeSmallIslands(*histos[iPlane], aConfig.islandFraction);
    applyMask(*aResult.clean[iPlane], *histos[iPlane]);
    if(status==-100) aResult.status = status;
  }
  return aResult;
}
////////////////////////////////////////////////////////////////////////////////
double getTotalCharge(const TH2D & hist){

  int nbinsX = hist.GetNbinsX();
  int nbinsY = hist.GetNbinsY();
  double totalCharge = 0;
  for(int x=1; x<=nbinsX; x++){
    for(int y=1; y<=nbinsY; y++){
      totalCharge += hist.GetBinContent(x, y);
    }
  }
  return totalCharge;
}
////////////////////////////////////////////////////////////////////////////////
double getTotalCharge_UVW(const PlaneHistos & histos){

  double totalCharge = 0;
  totalCharge += getTotalCharge(*histos[0]);
  totalCharge += getTotalCharge(*histos[1]);
  totalCharge += getTotalCharge(*histos[2]);
  return totalCharge;
}
////////////////////////////////////////////////////////////////////////////////
double getMaxCharge_time(const PlaneHistos & histos){

  NoAddDirectoryScope noDirectory;
  // charge per time bin of each plane
  // unique names: never reuse (and then delete) an existing "<histo>_px" object, see uniqueProjectionName()
  std::unique_ptr<TH1D> projU(histos[0]->ProjectionX(uniqueProjectionName("pxU").c_str()));
  std::unique_ptr<TH1D> projV(histos[1]->ProjectionX(uniqueProjectionName("pxV").c_str()));
  std::unique_ptr<TH1D> projW(histos[2]->ProjectionX(uniqueProjectionName("pxW").c_str()));

  std::unique_ptr<TH1D> sum(static_cast<TH1D*>(projU->Clone()));
  sum->Reset();
  sum->Clear();
  int nBins = projV->GetNbinsX();
  for(int i=1; i<=nBins; i++){
    double u = projU->GetBinContent(i);
    double v = projV->GetBinContent(i);
    double w = projW->GetBinContent(i);
    sum->SetBinContent(i, u+v+w);
  }
  return sum->GetMaximum();
}
////////////////////////////////////////////////////////////////////////////////
int countNonZeroPixels(const TH2D & hist){

  int nonZeroCount = 0;
  for(int x=1; x<=hist.GetNbinsX(); ++x){
    for(int y=1; y<=hist.GetNbinsY(); ++y){
      if(hist.GetBinContent(x, y) > 0) nonZeroCount++;
    }
  }
  return nonZeroCount;
}
////////////////////////////////////////////////////////////////////////////////
bool hasTriggerInYRange(TH2D & hist, double yCenter, double yWidth){

  int yBinLow  = hist.GetYaxis()->FindBin(yCenter - yWidth);
  int yBinHigh = hist.GetYaxis()->FindBin(yCenter + yWidth);
  int nBinsX = hist.GetNbinsX();
  for(int ix=1; ix<=nBinsX; ++ix){
    for(int iy=yBinLow; iy<=yBinHigh; ++iy){
      if(hist.GetBinContent(ix, iy) != 0) return true;
    }
  }
  return false;
}

} // namespace shu
