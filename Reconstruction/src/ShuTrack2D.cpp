////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 2: 2D reconstruction in one plane (see ShuTrack2D.h)
//
// The bodies are the original functions; differences: constants from Track2DConfig,
// histograms by reference, the DEBUG drawing blocks (std::cin pauses) removed and
// temporary histograms not attached to the current ROOT directory.
////////////////////////////////////////////////////////////////////////////////
#include <cmath>
#include <limits>
#include <memory>

#include <TH1D.h>
#include <TF1.h>
#include <TGraph.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>

#include "TPCReco/ShuTrack2D.h"
#include "TPCReco/ShuDenoising.h" // NoAddDirectoryScope

namespace shu {

////////////////////////////////////////////////////////////////////////////////
std::pair<TVector2, TVector2> findMostSeparatedPixels(const TH2D & hist){

  if(hist.GetEntries() < 2) return std::make_pair(TVector2(), TVector2());

  // Collect non-zero pixels
  std::vector<TVector2> nonZeroPixels;
  for(int x=1; x<=hist.GetNbinsX(); ++x){
    for(int y=1; y<=hist.GetNbinsY(); ++y){
      if(hist.GetBinContent(x, y) > 0){
        nonZeroPixels.emplace_back(hist.GetXaxis()->GetBinCenter(x),
                                   hist.GetYaxis()->GetBinCenter(y));
      }
    }
  }
  if(nonZeroPixels.size() < 2) return std::make_pair(TVector2(), TVector2());

  // Find the two most separated pixels (first pair in the loop order for equal distances)
  double maxDistance = -1;
  TVector2 end1, end2;
  for(size_t i=0; i<nonZeroPixels.size()-1; ++i){
    for(size_t j=i+1; j<nonZeroPixels.size(); ++j){
      double distance = (nonZeroPixels[j] - nonZeroPixels[i]).Mod();
      if(distance > maxDistance){
        maxDistance = distance;
        end1 = nonZeroPixels[i];
        end2 = nonZeroPixels[j];
      }
    }
  }
  return std::make_pair(end1, end2);
}
////////////////////////////////////////////////////////////////////////////////
std::tuple<TVector2, TVector2, TVector2> definePoints(const TH2D & hist, TVector2 end1, TVector2 end2){

  int maxBinX, maxBinY, maxBinZ;
  hist.GetMaximumBin(maxBinX, maxBinY, maxBinZ);
  double maxX = hist.GetXaxis()->GetBinCenter(maxBinX);
  double maxY = hist.GetYaxis()->GetBinCenter(maxBinY);
  TVector2 max(maxX, maxY);

  double dist1_to_end1 = (max - end1).Mod();
  double dist2_to_end2 = (max - end2).Mod();
  bool clone1_closer = (dist1_to_end1 < dist2_to_end2);

  TVector2 farEndpoint, nearEndpoint;
  TVector2 maxima = max;
  if(clone1_closer){
    farEndpoint  = end2;
    nearEndpoint = end1;
  }
  else {
    farEndpoint  = end1;
    nearEndpoint = end2;
  }
  return std::make_tuple(farEndpoint, nearEndpoint, maxima);
}
////////////////////////////////////////////////////////////////////////////////
TVector2 findMinima(const TH2D & hist, TVector2 farEndpoint, TVector2 maxima, const Track2DConfig & aConfig){

  NoAddDirectoryScope noDirectory;

  TVector2 lineVec = maxima - farEndpoint;
  double lineLength = aConfig.minimaLineExtension*lineVec.Mod();   // original: 1.5*|maxima-farEndpoint|
  TVector2 unitVec = lineVec.Unit();
  int nBins = aConfig.minimaNBins;                                 // original: 45
  TH1D chargeDistribution("chargeDistribution", "Charge Distribution Along Line", nBins, 0, lineLength);
  double stepSize = lineLength / nBins;
  for(int i=0; i<nBins; ++i){
    double distance = i * stepSize;
    TVector2 currentPoint = farEndpoint + unitVec * distance;
    // charge of the slab |(bin centre - current point).unitVec| < stepSize
    double totalCharge = 0;
    for(int x=1; x<=hist.GetNbinsX(); ++x){
      for(int y=1; y<=hist.GetNbinsY(); ++y){
        TVector2 binCenter(hist.GetXaxis()->GetBinCenter(x), hist.GetYaxis()->GetBinCenter(y));
        TVector2 relativeVec = binCenter - currentPoint;
        if(std::abs(relativeVec * unitVec) < stepSize){
          totalCharge += hist.GetBinContent(x, y);
        }
      }
    }
    chargeDistribution.SetBinContent(i + 1, totalCharge);
  }
  if(aConfig.minimaSmoothTimes>0) chargeDistribution.Smooth(aConfig.minimaSmoothTimes); // original: Smooth()

  // largest gradient in the second half of the distribution
  int binStart = chargeDistribution.FindBin(lineLength/2 + aConfig.minimaGradientStartOffset); // original: +2
  nBins = chargeDistribution.GetNbinsX();

  int maxGradientBin = 1;
  // ORIGINAL: std::numeric_limits<double>::min() (smallest POSITIVE double): a gradient is accepted only
  // if it is > 0; without a rising gradient the result is bin 1. "lowest": the largest gradient, also negative.
  double maxGradientValue = aConfig.minimaGradientInit=="lowest" ? std::numeric_limits<double>::lowest() :
                                                                   std::numeric_limits<double>::min();
  for(int bin=binStart; bin<nBins; bin++){
    double x1 = chargeDistribution.GetBinCenter(bin);
    double x2 = chargeDistribution.GetBinCenter(bin + 1);
    double y1 = chargeDistribution.GetBinContent(bin);
    double y2 = chargeDistribution.GetBinContent(bin + 1);
    double gradient = (y2 - y1) / (x2 - x1);
    if(gradient > maxGradientValue){
      maxGradientValue = gradient;
      maxGradientBin = bin;
    }
  }
  double alpha_to_min = chargeDistribution.GetBinCenter(maxGradientBin);
  TVector2 minima = farEndpoint + unitVec * alpha_to_min;
  return minima;
}
////////////////////////////////////////////////////////////////////////////////
std::pair<TVector2, TVector2> findLineEndpoints(TH2D & hist, double slope, double intercept, double step){

  (void)intercept; // the walk starts at the maximum bin, the intercept was not used in the original either
  int maxBinX, maxBinY, maxBinZ;
  hist.GetMaximumBin(maxBinX, maxBinY, maxBinZ);
  double maxX = hist.GetXaxis()->GetBinCenter(maxBinX);
  double maxY = hist.GetYaxis()->GetBinCenter(maxBinY);

  // Directions based on line parameters
  TVector2 direction(1, slope);
  direction = direction.Unit();

  // Start from max point and search in both directions
  TVector2 startPoint(maxX, maxY);
  TVector2 endPoint(maxX, maxY);

  TVector2 currentPoint = startPoint;
  while(true){
    currentPoint += direction * step; // original: 0.05 mm
    int binX = hist.GetXaxis()->FindBin(currentPoint.X());
    int binY = hist.GetYaxis()->FindBin(currentPoint.Y());
    if(binX < 1 || binX > hist.GetNbinsX() || binY < 1 || binY > hist.GetNbinsY()) break;
    if(hist.GetBinContent(binX, binY) > 0){
      endPoint = TVector2(hist.GetXaxis()->GetBinCenter(binX), hist.GetYaxis()->GetBinCenter(binY));
    }
  }

  // Search backward
  currentPoint = startPoint;
  while(true){
    currentPoint -= direction * step;
    int binX = hist.GetXaxis()->FindBin(currentPoint.X());
    int binY = hist.GetYaxis()->FindBin(currentPoint.Y());
    if(binX < 1 || binX > hist.GetNbinsX() || binY < 1 || binY > hist.GetNbinsY()) break;
    if(hist.GetBinContent(binX, binY) > 0){
      startPoint = TVector2(hist.GetXaxis()->GetBinCenter(binX), hist.GetYaxis()->GetBinCenter(binY));
    }
  }
  return {startPoint, endPoint};
}
////////////////////////////////////////////////////////////////////////////////
TVector2 closestVector(const TVector2 & alphaEnd, const TVector2 & first, const TVector2 & second){

  float distanceToFirst = (alphaEnd - first).Mod2();   // float, as in the original
  float distanceToSecond = (alphaEnd - second).Mod2();
  if(distanceToFirst < distanceToSecond) return first;
  return second;
}
////////////////////////////////////////////////////////////////////////////////
std::tuple<TVector2, TVector2, TVector2, TVector2> fitAlphaEnd4(const TH2D & hist, TVector2 alphaEnd, TVector2 vertex,
                                                                 double & chi2PerNdf, int & fitStatus,
                                                                 const Track2DConfig & aConfig){
  NoAddDirectoryScope noDirectory;
  fitStatus = 0;

  // Clone histogram for masking
  auto maskedHist = std::unique_ptr<TH2D>(static_cast<TH2D*>(hist.Clone("maskedHist")));

  // bounds of ALL non-empty pixels; pixels on the alpha side of the vertex (projection on
  // vertex->alphaEnd >= 0) are fitted, the others are removed from the masked copy
  double minX = std::numeric_limits<double>::max();
  double maxX = std::numeric_limits<double>::lowest();
  double minY = std::numeric_limits<double>::max();
  double maxY = std::numeric_limits<double>::lowest();
  std::vector<double> alphaX, alphaY;
  for(int x=1; x<=hist.GetNbinsX(); ++x){
    for(int y=1; y<=hist.GetNbinsY(); ++y){
      double currentValue = hist.GetBinContent(x, y);
      if(currentValue <= 0.0) continue;  // Skip empty bins

      double xPos = hist.GetXaxis()->GetBinCenter(x);
      double yPos = hist.GetYaxis()->GetBinCenter(y);
      minX = std::min(minX, xPos);
      maxX = std::max(maxX, xPos);
      minY = std::min(minY, yPos);
      maxY = std::max(maxY, yPos);

      TVector2 currentPoint(xPos, yPos);
      TVector2 minToPoint = currentPoint - vertex;
      TVector2 minToAlpha = alphaEnd - vertex;
      double dotProduct = minToPoint * minToAlpha;
      if(dotProduct >= 0){
        alphaX.push_back(xPos);
        alphaY.push_back(yPos);
      }
      else {
        maskedHist->SetBinContent(x, y, 0);
      }
    }
  }

  // Create TGraph for fitting (unweighted pixel positions)
  auto alphaGraph = std::make_unique<TGraph>(alphaX.size(), alphaX.data(), alphaY.data());

  const double failed = aConfig.failedFitValue; // original: -1000
  auto failedFit = [&](){
    fitStatus = -1;
    return std::make_tuple(TVector2(failed, failed), TVector2(failed, failed), TVector2(failed, failed), TVector2(failed, failed));
  };

  double fittedGradient = 0, fittedIntercept = 0, initialM = 0, initialC = 0;
  double deltaX = maxX - minX;
  double deltaY = maxY - minY;

  if(std::abs(deltaX) < std::abs(deltaY)){
    // Flip axes if vertical range is greater: fit x = [0] + [1]*y
    auto swappedGraph = std::make_unique<TGraph>(alphaX.size(), alphaY.data(), alphaX.data());
    auto swappedFit = std::make_unique<TF1>("swappedLinearFit", "[0] + [1]*x", minY, maxY);
    initialM = (alphaEnd.X() - vertex.X()) / (alphaEnd.Y() - vertex.Y());
    initialC = vertex.X() - initialM * vertex.Y();
    swappedFit->SetParameters(initialM, initialC); // [0]=slope, [1]=intercept: starting values in this order in the original
    TFitResultPtr fitResult = swappedGraph->Fit(swappedFit.get(), aConfig.fitOption.c_str());
    if(fitResult==-1) return failedFit();
    fittedGradient = 1.0 / swappedFit->GetParameter(1);
    fittedIntercept = -swappedFit->GetParameter(0) / swappedFit->GetParameter(1);
    double chi2 = fitResult->Chi2();
    int ndf = fitResult->Ndf();
    chi2PerNdf = chi2 / ndf;
  }
  else {
    // Standard fit: y = [0] + [1]*x
    auto constrainedFit = std::make_unique<TF1>("constrainedLinearFit", "[0] + [1]*x", minX, maxX);
    initialM = (alphaEnd.Y() - vertex.Y()) / (alphaEnd.X() - vertex.X());
    initialC = vertex.Y() - initialM * vertex.X();
    constrainedFit->SetParameters(initialC, initialM);
    TFitResultPtr fitResult = alphaGraph->Fit(constrainedFit.get(), aConfig.fitOption.c_str());
    if(fitResult==-1) return failedFit();
    fittedGradient = constrainedFit->GetParameter(1);
    fittedIntercept = constrainedFit->GetParameter(0);
    double chi2 = fitResult->Chi2();
    int ndf = fitResult->Ndf();
    chi2PerNdf = chi2 / ndf;
  }

  // Find line endpoints and closest points
  auto ends = findLineEndpoints(*maskedHist, fittedGradient, fittedIntercept, aConfig.endpointStep);
  TVector2 alpha = closestVector(alphaEnd, ends.first, ends.second);
  TVector2 vert = closestVector(vertex, ends.first, ends.second);

  // two points of the fitted line (original: x=-10 and x=44), ordered vertex -> alpha
  double x1 = aConfig.fitDirectionX1;
  double x2 = aConfig.fitDirectionX2;
  double yOnLine1 = fittedGradient * x1 + fittedIntercept;
  double yOnLine2 = fittedGradient * x2 + fittedIntercept;
  TVector2 point1(x1, yOnLine1);
  TVector2 point2(x2, yOnLine2);

  TVector2 vertexToAlpha = alpha - vert;
  TVector2 point1ToPoint2 = point2 - point1;
  double dotProduct = vertexToAlpha.X() * point1ToPoint2.X() + vertexToAlpha.Y() * point1ToPoint2.Y();
  TVector2 point1_v, point2_a;
  if(dotProduct > 0){
    point1_v = point1;  // equivalent to vertex
    point2_a = point2;  // equivalent to alpha
  }
  else {
    point1_v = point2;
    point2_a = point1;
  }
  return std::make_tuple(vert, alpha, point1_v, point2_a);
}
////////////////////////////////////////////////////////////////////////////////
double findHistProperties(const TH2D & hist){

  double contentX1 = hist.GetXaxis()->GetBinCenter(1);
  double contentX2 = hist.GetXaxis()->GetBinCenter(2);
  return contentX2-contentX1;
}
////////////////////////////////////////////////////////////////////////////////
PlanePoints findImprovedMinima4(const TH2D & hist, TRandom3 & rand2, const Track2DConfig & aConfig,
                                const TVector2 * vertexSeed){

  PlanePoints aResult;

  auto pixels = findMostSeparatedPixels(hist);
  TVector2 end1 = std::get<0>(pixels);
  TVector2 end2 = std::get<1>(pixels);

  auto points = definePoints(hist, end1, end2);
  TVector2 farEndpoint  = std::get<0>(points);
  TVector2 nearEndpoint = std::get<1>(points);
  TVector2 maxima       = std::get<2>(points);
  // vertex candidate: charge gradient along farEndpoint -> maximum (original), or the external seed (hybrid)
  TVector2 minima = vertexSeed ? *vertexSeed : findMinima(hist, farEndpoint, maxima, aConfig);
  aResult.vertexSeeded = (vertexSeed!=nullptr);

  auto updatedPoints = fitAlphaEnd4(hist, farEndpoint, minima, aResult.chi2pdof, aResult.fitStatus, aConfig);
  TVector2 vertex   = std::get<0>(updatedPoints);
  TVector2 alphaEnd = std::get<1>(updatedPoints);
  TVector2 p1_vert_fitDir  = std::get<2>(updatedPoints);
  TVector2 p2_alpha_fitDir = std::get<3>(updatedPoints);

  if(aConfig.ditheringEnabled){
    double timeWidth = findHistProperties(hist);     // (mm)
    double stripWidth = aConfig.ditherStripWidth;    // (mm), original: 1.5
    const double tf = aConfig.ditherTimeFraction;    // original: 0.5
    const double sf = aConfig.ditherStripFraction;   // original: 0.5
    // The expressions keep the form of the original, so that the same compiler draws the random
    // numbers in the same order (the order of evaluation of the two arguments is not specified).
    vertex.Set(
      vertex.X() + rand2.Uniform(-tf*timeWidth, tf*timeWidth),
      vertex.Y() + rand2.Uniform(-sf*stripWidth, sf*stripWidth)
    );
    alphaEnd.Set(
      alphaEnd.X() + rand2.Uniform(-tf*timeWidth, tf*timeWidth),
      alphaEnd.Y() + rand2.Uniform(-sf*stripWidth, sf*stripWidth)
    );
    nearEndpoint.Set(
      nearEndpoint.X() + rand2.Uniform(-tf*timeWidth, tf*timeWidth),
      nearEndpoint.Y() + rand2.Uniform(-sf*stripWidth, sf*stripWidth)
    );
    maxima.Set(
      maxima.X() + rand2.Uniform(-tf*timeWidth, tf*timeWidth),
      maxima.Y() + rand2.Uniform(-sf*stripWidth, sf*stripWidth)
    );
  }
  aResult.vertex = vertex;
  aResult.alphaEnd = alphaEnd;
  aResult.carbonEnd = nearEndpoint;
  aResult.maxima = maxima;
  aResult.vertexFitDir = p1_vert_fitDir;
  aResult.alphaFitDir = p2_alpha_fitDir;
  return aResult;
}
////////////////////////////////////////////////////////////////////////////////
std::vector<double> chargeDistribution(const TH2D & hist, const PlanePoints & points){

  TVector2 midpoint = points.vertex;
  TVector2 end1 = points.alphaEnd;
  TVector2 end2 = points.carbonEnd;

  // direction alpha end ----> carbon end
  TVector2 lineVec = end2 - end1;
  TVector2 unitVec = lineVec.Unit();
  TVector2 parVec(unitVec.X(), unitVec.Y());

  double leftCharge = 0.0;   // carbon side of the vertex
  double rightCharge = 0.0;  // alpha side of the vertex
  int nBinsX = hist.GetNbinsX();
  int nBinsY = hist.GetNbinsY();
  for(int i=1; i<=nBinsX; ++i){
    for(int j=1; j<=nBinsY; ++j){
      double x = hist.GetXaxis()->GetBinCenter(i);
      double y = hist.GetYaxis()->GetBinCenter(j);
      double content = hist.GetBinContent(i, j);
      TVector2 pointVec(x, y);
      TVector2 relativeVec = pointVec - midpoint;
      if(parVec.X() * relativeVec.X() + parVec.Y() * relativeVec.Y() > 0){
        leftCharge += content;
      }
      else {
        rightCharge += content;
      }
    }
  }
  return {leftCharge, rightCharge};
}

} // namespace shu
