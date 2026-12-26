// mc_make_strip_response.cpp - generates the strip response file needed by the TPCDigitizerSRC Monte Carlo module
// for a given TPC working point (geometry file: drift velocity, sampling rate) and diffusion hypothesis.
// Same procedure as generateResponse() in Reconstruction/examples/testStripResponseCalculator.cxx, as a
// compiled program (the ROOT macro needs the TPCReco dictionaries in the interpreter).
//
// Usage: mc_make_strip_response GEOMETRY_FILE SIGMA_XY_MM SIGMA_Z_MM PEAKING_TIME_NS [N_POINTS_SPACE] [N_POINTS_TIME] [OUTPUT_DIR]
//   e.g. mc_make_strip_response geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat 0.5 0.8 232 10000000 10000000 .
// Output: OUTPUT_DIR/StripResponseModel_7x50x14_S<f>MHz_V<v>cmus_T<sxy>mm_L<sz>mm_P<t>ns.root
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/StripResponseCalculator.h"

int main(int argc, char ** argv){
  if(argc<5){
    std::cout<<"Usage: "<<argv[0]<<" GEOMETRY_FILE SIGMA_XY_MM SIGMA_Z_MM PEAKING_TIME_NS [N_POINTS_SPACE=10000000] [N_POINTS_TIME=10000000] [OUTPUT_DIR=.]"<<std::endl;
    return 1;
  }
  const std::string geometryFile = argv[1];
  const double sigmaXY = std::atof(argv[2]), sigmaZ = std::atof(argv[3]), peakingTime = std::atof(argv[4]);
  const long nPointsSpace = argc>5 ? std::atol(argv[5]) : 10000000L;
  const long nPointsTime  = argc>6 ? std::atol(argv[6]) : 10000000L;
  const std::string outputDir = argc>7 ? argv[7] : ".";
  const int nStrips = 7, nPads = 14, nCells = 50, nBinsSpace = 10, nBinsTime = 20; // values used by TPCDigitizerSRC configs

  auto geo = std::make_shared<GeometryTPC>(geometryFile.c_str(), false);
  geo->SetTH2PolyPartition(3*200, 2*200);
  StripResponseCalculator calc(geo, nStrips, nCells, nPads, sigmaXY, sigmaZ, peakingTime);
  const std::string fileName = outputDir+"/"+StripResponseCalculator::generateRootFileName(
      nStrips, nCells, nPads, sigmaXY, sigmaZ, peakingTime, geo->GetSamplingRate(), geo->GetDriftVelocity());
  if(calc.loadHistograms(fileName.c_str())){
    std::cout<<"Response file already exists: "<<fileName<<std::endl;
    return 0;
  }
  std::cout<<"Drift velocity "<<geo->GetDriftVelocity()<<" cm/us, sampling "<<geo->GetSamplingRate()<<" MHz, sigmaXY "
           <<sigmaXY<<" mm, sigmaZ "<<sigmaZ<<" mm, peaking time "<<peakingTime<<" ns"<<std::endl;
  calc.initializeStripResponse(nPointsSpace, nBinsSpace);
  calc.initializeTimeResponse(nPointsTime, nBinsTime);
  calc.saveHistograms(fileName.c_str());
  std::cout<<"Strip response saved to: "<<fileName<<std::endl;
  return 0;
}
