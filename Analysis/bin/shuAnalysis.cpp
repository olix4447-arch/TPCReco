/******************************************************************************
 * shuAnalysis  --  VERSION 1 : minimal port to the current TPCReco (devel_AK)
 *
 * Source: the hand-cleaned shuAnalysis.cpp (functions used by main() only).
 * The reconstruction code (histogram processing, 2D fits, 3D composition,
 * output tree) is kept VERBATIM.  The only modifications are marked with the
 * tag [PORT] and are listed here:
 *
 *  [PORT-1] includes: removed headers of the old MonteCarlo/EventSourceMC
 *           modules (EventGenerator.h, SimEvent.h, EventSourceMC.h; nothing of
 *           them was used) and added the headers that used to come in
 *           indirectly (TRandom3.h, TGraph.h, TROOT.h, <chrono>).
 *  [PORT-2] findMinima(): the cleaned file had
 *              std::numeric_limits<double>::lowerst(); //min();
 *           which does not compile ("lowerst" does not exist).  The value of
 *           the ORIGINAL code, std::numeric_limits<double>::min(), is restored
 *           (i.e. the smallest POSITIVE double: only rising gradients are
 *           accepted, otherwise bin 1 is used - exactly as in the original).
 *  [PORT-3] mainloop(): missing ';' after "isFlipped = (mag_carbon> mag_alpha)".
 *  [PORT-4] EventSourceBase::numberOfEntries() is called numberOfEvents() in
 *           the current TPCReco (same meaning for one GRAW file per AsAd).
 *  [PORT-5] EventSourceGRAW::setRemovePedestal() does not exist any more;
 *           pedestal removal is switched with the key "remove" of the
 *           "pedestal" block given to configurePedestal().  The old code
 *           forced removal ON, so "remove"=true is put into the block.
 *           A missing "pedestal" block (crash in the old code) falls back to
 *           the TPCReco defaults of allowedOptions.json.
 *  [PORT-6] configuration: besides the old flat keys (dataFile, geometryFile,
 *           outputName, draw, pedestal) the nested keys of the current
 *           TPCReco configs (input.dataFile, input.geometryFile) are accepted.
 *           --geometryFile (was read but never declared) and --seed were added
 *           to the command line options.
 *  [PORT-7] random dithering of the 2D points: TRandom3 seed.  Default
 *           time(NULL) as before; --seed N (N>0) gives reproducible output.
 *  [PORT-8] usage check: argc<2 (was argc<1, which can never be true and led
 *           to a crash without a config file).
 *  [PORT-9] main() returns 0 after a successful run (it returned 1, so the run
 *           script stopped with "shuAnalysis failed" after the first chunk).
 *  [PORT-10] getMaxCharge_time(): the cloned histogram is detached from the
 *           current ROOT directory before Clear() empties its name. Renaming an
 *           object kept in the directory's hash list made its deletion crash
 *           (segmentation violation in TList::RecursiveRemove with ROOT 6.34,
 *           first event). The computed value is not changed.
 *
 * Output: file BATCH_<outputName> with the TTree "tree" - identical branches
 * as produced by the old program.
 ******************************************************************************/
#include <cstdlib>
#include <iostream>
#include <vector>
#include <cmath>
#include <limits>
#include <memory>
#include <algorithm>
#include <ctime>
#include <map>
#include <random>
#include <tuple>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TMarker.h"
#include "TLatex.h"
#include "TString.h"
#include "TStopwatch.h"
#include "TApplication.h"
#include "TMatrixD.h"
#include "TLine.h"
#include "TVector2.h"
#include "TStyle.h"
#include "TFitResult.h"
#include "TF1.h"
#include "TGraph.h"    // [PORT-1] used to come in indirectly
#include "TRandom3.h"  // [PORT-1] used to come in via EventSourceMC.h
#include "TROOT.h"     // [PORT-1] gROOT (clearROOTMemory)
#include <chrono>      // [PORT-1] event time

#include "Math/EulerAngles.h"
#include "Math/LorentzRotation.h"

#include <boost/program_options.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/xml_parser.hpp>

//#include "TPCReco/EventGenerator.h"   // [PORT-1] old MonteCarlo module, not used
#include "TPCReco/EventInfo.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/PEventTPC.h"
#include "TPCReco/EventTPC.h"
#include "TPCReco/EventFilter.h"
#include "TPCReco/RawSignal_tree_analysis.h"
#include "TPCReco/RunIdParser.h"
#include "TPCReco/colorText.h"
//#include "TPCReco/SimEvent.h"         // [PORT-1] old MonteCarlo module, not used

#include "TPCReco/EventSourceROOT.h"
//#include "TPCReco/EventSourceMC.h"    // [PORT-1] not used
#ifdef WITH_GET
#include "TPCReco/EventSourceGRAW.h"
#include "TPCReco/EventSourceMultiGRAW.h"
#endif




////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////



int mainloop(std::shared_ptr<EventSourceBase> myEventSource, std::string chunk_string, bool draw, UInt_t seed); // [PORT-7] seed
std::tuple<std::shared_ptr<TH2D>, std::shared_ptr<TH2D>, std::shared_ptr<TH2D>>  processHistograms(std::shared_ptr<TH2D> UHist2D_mask,std::shared_ptr<TH2D> VHist2D_mask,std::shared_ptr<TH2D> WHist2D_mask,double percentageThresh, int &check);
std::tuple<TVector2, TVector2, TVector2, TVector2, TVector2, TVector2>  findImprovedMinima4(const std::shared_ptr<TH2D>& hist,TRandom3& rand2,double &chi2Pdof1,bool& trackFound);
std::tuple<TVector2, TVector2, TVector2, TVector2>  fitAlphaEnd4(const std::shared_ptr<TH2D>& hist,TVector2 alphaEnd,TVector2 vertex,double &chi2PerNdf);
std::tuple<std::tuple<TVector3, TVector3, TVector3, TVector3, TVector3>,
           std::tuple<TVector3, TVector3, TVector3, TVector3, TVector3>,
           std::tuple<TVector3, TVector3, TVector3, TVector3, TVector3>>
get2pxyz(std::tuple<TVector2, TVector2, TVector2, TVector2, TVector2, TVector2> U,
         std::tuple<TVector2, TVector2, TVector2, TVector2, TVector2, TVector2> V,
         std::tuple<TVector2, TVector2, TVector2, TVector2, TVector2, TVector2> W,
         std::shared_ptr<EventTPC> event);
std::pair<TVector2, TVector2> FindMostSeparatedPixels(const std::shared_ptr<TH2D>& hist);
TVector2 findMinima(const std::shared_ptr<TH2D>& hist,TVector2 farEndpoint,TVector2 maxima);
std::tuple<TVector2, TVector2, TVector2> 
definePoints(const std::shared_ptr<TH2D>& hist,TVector2 end1,TVector2 end2);

void applyThreshold(std::shared_ptr<TH2D> hist);
int removeSmallIslands(std::shared_ptr<TH2D> hist, double threshold);
void findIsland(std::shared_ptr<TH2D> hist, int x, int y, double threshold, std::vector<std::pair<int,int>>& island);
void applyMask(std::shared_ptr<TH2D> hist, std::shared_ptr<TH2D> mask);
void setROI(const std::shared_ptr<TH2D>& inputHist);


double getTotalCharge(std::shared_ptr<TH2D> hist);
double getTotalCharge_UVW(std::tuple<std::shared_ptr<TH2D>, std::shared_ptr<TH2D>, std::shared_ptr<TH2D>> histTuple);
double getMaxCharge_time(std::tuple<std::shared_ptr<TH2D>, std::shared_ptr<TH2D>,std::shared_ptr<TH2D>> histTuple);
std::vector<double> chargeDistribution(std::shared_ptr<TH2D> hist,std::tuple<TVector2, TVector2, TVector2,TVector2, TVector2, TVector2> points);

double findHistProperties(std::shared_ptr<TH2D> hist);
int CountNonZeroPixels(const std::shared_ptr<TH2D>& hist);
TVector2 closestVector(const TVector2& alphaEnd, const TVector2& first, const TVector2& second);
void clearROOTMemory();

std::tuple<TLine, TLine, TLine, TLine, TLine, TLine>
reProject(TVector3 alpha, TVector3 carbon, TVector3 vertex, std::shared_ptr<EventTPC> event);

std::tuple<TGraph*, TGraph*, TGraph*, TGraph*> 
getPoints(const std::tuple<TVector2, TVector2, TVector2, TVector2, TVector2, TVector2>& points);



boost::program_options::variables_map parseCmdLineArgs(int argc, char **argv){
	boost::program_options::options_description cmdLineOptDesc("Allowed options");
	cmdLineOptDesc.add_options()
		("help", "produce help message")
		("outputName",  boost::program_options::value<std::string>(), "string - path to data file (OFFLINE) or directory (ONLINE). Overrides the value from the config file. In multi-GRAW mode specify several files separated by commas.")
		("dataFile",  boost::program_options::value<std::string>(), "string - path to data file (OFFLINE) or directory (ONLINE). Overrides the value from the config file. In multi-GRAW mode specify several files separated by commas.")
		("singleAsadGrawFile", boost::program_options::value<bool>(), "bool - Flag enabling multi-GRAW mode. One file stream per each AsAd board.")
		("draw", boost::program_options::value<bool>(), "bool - Flag enabling multi-GRAW mode. One file stream per each AsAd board.")
		("removePedestal",  boost::program_options::value<bool>(), "bool - Flag to control pedestal removal. Overrides the value from config file.")
		("geometryFile",  boost::program_options::value<std::string>(), "string - geometry file. Overrides the value from the config file.") // [PORT-6] was read in main() but never declared
		("seed",  boost::program_options::value<unsigned int>(), "uint - TRandom3 seed of the point dithering (0 or absent: time(NULL) as in the original)") // [PORT-7]
		("recoClusterEnable",  boost::program_options::value<bool>(), "bool - Flag to enable RECO cluster.")
		("recoClusterThreshold",  boost::program_options::value<double>(), "double - ADC threshold above pedestal for RECO cluster.")
		("recoClusterDeltaStrips",  boost::program_options::value<int>(), "int - Envelope in strip units around seed hits for RECO cluster.")
		("recoClusterDeltaTimeCells",  boost::program_options::value<int>(), "int - Envelope in time cell units around seed hits for RECO cluster.")
	    ("intList", boost::program_options::value<std::vector<int>>()->multitoken(), "list of integers");  // <-- ADD THIS
	boost::program_options::variables_map varMap;        
	boost::program_options::store(boost::program_options::parse_command_line(argc, argv, cmdLineOptDesc), varMap);
	boost::program_options::notify(varMap); 
	if (varMap.count("help")) {
		std::cout<<cmdLineOptDesc<<std::endl;
		exit(1);
	}
	return varMap;
}







void setROI(const std::shared_ptr<TH2D>& inputHist) {
    auto projX = inputHist->ProjectionX();
    auto projY = inputHist->ProjectionY();
    double maxX = projX->GetMaximum() * 0.2;
    double maxY = projY->GetMaximum() * 0.2;
    int xMin = projX->FindFirstBinAbove(maxX);
    int xMax = projX->FindLastBinAbove(maxX);
    int yMin = projY->FindFirstBinAbove(maxY);
    int yMax = projY->FindLastBinAbove(maxY);
    inputHist->GetXaxis()->SetRange(std::max(1, xMin - 122), std::min(inputHist->GetNbinsX(), xMax + 122));
    inputHist->GetYaxis()->SetRange(std::max(1, yMin - 50), std::min(inputHist->GetNbinsY(), yMax + 50));
    inputHist->GetXaxis()->SetRange(-80,800);

}




std::tuple<TVector2, TVector2,TVector2> definePoints(const std::shared_ptr<TH2D>& hist,TVector2 end1,TVector2 end2 ){
	

	int maxBinX, maxBinY, maxBinZ;
	hist->GetMaximumBin(maxBinX, maxBinY, maxBinZ);
	double maxX = hist->GetXaxis()->GetBinCenter(maxBinX);
	double maxY = hist->GetYaxis()->GetBinCenter(maxBinY);

	TVector2 max(maxX, maxY);

	double dist1_to_end1 = (max - end1).Mod();
	double dist2_to_end2 = (max - end2).Mod();
	bool clone1_closer = (dist1_to_end1 < dist2_to_end2);

	//std::cout <<dist1_to_end1 <<" , " << dist2_to_end2 << std::endl;

    TVector2 farEndpoint  ;
    TVector2 nearEndpoint ;
    TVector2 maxima ;

	if(clone1_closer){
		farEndpoint  =end2;
		nearEndpoint =end1;
		maxima = max;
	}else{
		farEndpoint  =end1;
		nearEndpoint =end2;
		maxima = max;
	}


    return std::make_tuple(farEndpoint,nearEndpoint,maxima);


}

///////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////

TVector2 findMinima(const std::shared_ptr<TH2D>& hist,TVector2 farEndpoint,TVector2 maxima ){

 	TVector2 lineVec = maxima - farEndpoint;
  	double lineLength = 1.5*lineVec.Mod();
  	TVector2 unitVec = lineVec.Unit();
	int nBins = 45; 
	TH1D chargeDistribution("chargeDistribution", "Charge Distribution Along Line", nBins, 0, lineLength);
	double stepSize = lineLength / nBins;
	for (int i = 0; i < nBins; ++i) {
		double distance = i * stepSize;
		TVector2 currentPoint = farEndpoint + unitVec * distance;

		double totalCharge = 0;
		for (int x = 1; x <= hist->GetNbinsX(); ++x) {
			for (int y = 1; y <= hist->GetNbinsY(); ++y) {

				TVector2 binCenter(hist->GetXaxis()->GetBinCenter(x), hist->GetYaxis()->GetBinCenter(y));
				TVector2 relativeVec = binCenter - currentPoint;
				
				if (std::abs(relativeVec * unitVec) < stepSize) { 
					totalCharge += hist->GetBinContent(x, y);
				}
			}
		}
		chargeDistribution.SetBinContent(i + 1, totalCharge);
	}
	chargeDistribution.Smooth();


	// now we have the charge distribution we look for the maxgradient in the second half of the distribution

	int binStart = chargeDistribution.FindBin(lineLength/2 + 2);
    nBins = chargeDistribution.GetNbinsX();

    int maxGradientBin = 1;
    // [PORT-2] cleaned file: std::numeric_limits<double>::lowerst(); (does not compile).
    //          ORIGINAL value restored: min() = smallest POSITIVE double, so only a rising
    //          gradient can be selected; without one maxGradientBin stays 1.
    double maxGradientValue = std::numeric_limits<double>::min();  // Start with highest possible value
    for (int bin = binStart; bin < nBins; bin++) {
        // Get bin centers and contents
        double x1 = chargeDistribution.GetBinCenter(bin);
        double x2 = chargeDistribution.GetBinCenter(bin + 1);
        double y1 = chargeDistribution.GetBinContent(bin);
        double y2 = chargeDistribution.GetBinContent(bin + 1);

        double gradient = (y2 - y1) / (x2 - x1);
        // Update maximum if this gradient is more negative
        if (gradient > maxGradientValue) {
            maxGradientValue = gradient;
            maxGradientBin = bin;
        }
    }

    double alpha_to_min = chargeDistribution.GetBinCenter(maxGradientBin);

    TVector2 minima = farEndpoint + unitVec * alpha_to_min;

	bool DEBUG=false;
	if(DEBUG){
		auto p4 = new TCanvas("p4","p4",600,600);
		p4->cd();chargeDistribution.Draw("HIST");

		p4->Update();
		p4->Modified();

		std::cout << "maxGradientValue = "<<maxGradientValue<<std::endl;
		std::cout << "maxGradientBin = "<<maxGradientBin<<std::endl;
		std::cout << "alpha_to_min = "<<alpha_to_min<<std::endl;

		char step;
		std::cin>>step;
	}
	//chargeDistribution.SaveAs("proj_along_toFindMinima.root");


	return minima;

}





std::pair<TVector2, TVector2> findLineEndpoints(TH2D* hist, double slope, double intercept) {

    int maxBinX, maxBinY,maxBinZ;
    
	hist->GetMaximumBin(maxBinX, maxBinY,maxBinZ);
    double maxX = hist->GetXaxis()->GetBinCenter(maxBinX);
    double maxY = hist->GetYaxis()->GetBinCenter(maxBinY);

    
    // Directions based on line parameters
    TVector2 direction(1, slope);
    direction = direction.Unit();
    
    // Start from max point and search in both directions
    TVector2 startPoint(maxX, maxY);
    TVector2 endPoint(maxX, maxY);
    
    TVector2 currentPoint = startPoint;
    while (true) {
        currentPoint += direction * 0.05; // Small step
        //currentPoint += direction * 0.0001; // Small step
        int binX = hist->GetXaxis()->FindBin(currentPoint.X());
        int binY = hist->GetYaxis()->FindBin(currentPoint.Y());
        
        // Check histogram bounds
        if (binX < 1 || binX > hist->GetNbinsX() ||
            binY < 1 || binY > hist->GetNbinsY()) {
            break;
        }
        
        if (hist->GetBinContent(binX, binY) > 0) {
			endPoint = TVector2(hist->GetXaxis()->GetBinCenter(binX),hist->GetYaxis()->GetBinCenter(binY)  );
            //endPoint = currentPoint;
        }// else {
         //   break;
         //}
    }
    
    // Search backward
    currentPoint = startPoint;
    while (true) {
        //currentPoint -= direction * 0.0001; // Small step
        currentPoint -= direction * 0.05; // Small step
        int binX = hist->GetXaxis()->FindBin(currentPoint.X());
        int binY = hist->GetYaxis()->FindBin(currentPoint.Y());
        
        // Check histogram bounds
        if (binX < 1 || binX > hist->GetNbinsX() ||
            binY < 1 || binY > hist->GetNbinsY()) {
            break;
        }
        
        if (hist->GetBinContent(binX, binY) > 0) {
            //startPoint = currentPoint;
			startPoint = TVector2(hist->GetXaxis()->GetBinCenter(binX),hist->GetYaxis()->GetBinCenter(binY)  );
        } //else {
          //  break;
          //}
    }
    return {startPoint, endPoint};
}








TVector2 closestVector(const TVector2& alphaEnd, const TVector2& first, const TVector2& second) {
    float distanceToFirst = (alphaEnd - first).Mod2();  // Calculate distance to ends.first
    float distanceToSecond = (alphaEnd - second).Mod2(); // Calculate distance to ends.second

    if (distanceToFirst < distanceToSecond) {
        return first; // ends.first is closer
    } else {
        return second; // ends.second is closer
    }
}



std::tuple<TVector2, TVector2,TVector2,TVector2> fitAlphaEnd4(const std::shared_ptr<TH2D>& hist, TVector2 alphaEnd, TVector2 vertex, double &chi2PerNdf) {
    // Clone histogram for masking
    auto maskedHist = std::unique_ptr<TH2D>(static_cast<TH2D*>(hist->Clone("maskedHist")));

    // Variables to track bounds and points for fitting
    double minX = std::numeric_limits<double>::max();
    double maxX = std::numeric_limits<double>::lowest();
    double minY = std::numeric_limits<double>::max();
    double maxY = std::numeric_limits<double>::lowest();
    std::vector<double> alphaX, alphaY;

    // Loop through histogram bins
    for (int x = 1; x <= hist->GetNbinsX(); ++x) {
        for (int y = 1; y <= hist->GetNbinsY(); ++y) {
            double currentValue = hist->GetBinContent(x, y);
            if (currentValue <= 0.0) continue;  // Skip empty bins

            double xPos = hist->GetXaxis()->GetBinCenter(x);
            double yPos = hist->GetYaxis()->GetBinCenter(y);

            // Update bounds
            minX = std::min(minX, xPos);
            maxX = std::max(maxX, xPos);
            minY = std::min(minY, yPos);
            maxY = std::max(maxY, yPos);

            TVector2 currentPoint(xPos, yPos);
            TVector2 minToPoint = currentPoint - vertex;
            TVector2 minToAlpha = alphaEnd - vertex;

            // Project point along the vertex-alphaEnd vector
            double dotProduct = minToPoint * minToAlpha; // Dot product
            if (dotProduct >= 0) {
               // for(int K =0;K<currentValue;K++){
					alphaX.push_back(xPos);
                	alphaY.push_back(yPos);
				//}
            } else {
                maskedHist->SetBinContent(x, y, 0);
            }
        }
    }

    // Create TGraph for fitting
    auto alphaGraph = std::make_unique<TGraph>(alphaX.size(), alphaX.data(), alphaY.data());

    // Fit parameters
    double fittedGradient, fittedIntercept, initialM, initialC;
    double deltaX = maxX - minX;
    double deltaY = maxY - minY;


    if (std::abs(deltaX) < std::abs(deltaY)) {
        // Flip axes if vertical range is greater
        auto swappedGraph = std::make_unique<TGraph>(alphaX.size(), alphaY.data(), alphaX.data());
        auto swappedFit = std::make_unique<TF1>("swappedLinearFit", "[0] + [1]*x", minY, maxY);

        initialM = (alphaEnd.X() - vertex.X()) / (alphaEnd.Y() - vertex.Y());
        initialC = vertex.X() - initialM * vertex.Y();
        swappedFit->SetParameters(initialM, initialC);
        TFitResultPtr fitResult = swappedGraph->Fit(swappedFit.get(), "QEMS");
		
		if (fitResult==-1){
			return std::make_tuple(TVector2(-1000,-1000), TVector2(-1000,-1000) , TVector2(-1000,-1000) , TVector2(-1000,-1000) );
		}

        fittedGradient = 1.0 / swappedFit->GetParameter(1);
        fittedIntercept = -swappedFit->GetParameter(0) / swappedFit->GetParameter(1);

		double chi2 = fitResult->Chi2();
		int ndf = fitResult->Ndf();

		chi2PerNdf = chi2 / ndf;
		//std::cout << "Chi-squared: " << chi2 << ", Degrees of freedom: " << ndf << std::endl;
		//std::cout << "Chi-squared per degree of freedom: " << chi2PerNdf << std::endl;

    } else {
        // Standard fit
        auto constrainedFit = std::make_unique<TF1>("constrainedLinearFit", "[0] + [1]*x", minX, maxX);

        initialM = (alphaEnd.Y() - vertex.Y()) / (alphaEnd.X() - vertex.X());
        initialC = vertex.Y() - initialM * vertex.X();
        constrainedFit->SetParameters(initialC, initialM);
        TFitResultPtr fitResult =alphaGraph->Fit(constrainedFit.get(), "QEMS");

		if (fitResult==-1){
			return std::make_tuple(TVector2(-1000,-1000), TVector2(-1000,-1000), TVector2(-1000,-1000) , TVector2(-1000,-1000) );
		}
        fittedGradient = constrainedFit->GetParameter(1);
        fittedIntercept = constrainedFit->GetParameter(0);

		double chi2 = fitResult->Chi2();
		int ndf = fitResult->Ndf();

		chi2PerNdf = chi2 / ndf;
		//std::cout << "Chi-squared: " << chi2 << ", Degrees of freedom: " << ndf << std::endl;
		//std::cout << "Chi-squared per degree of freedom: " << chi2PerNdf << std::endl;
    }

    // Debugging plot
    bool DEBUG = false;
    if (DEBUG) {
        TCanvas c1("c1", "Alpha End Fitting", 800, 600);
        maskedHist->Draw("COLZ");

        TLine fittedLine(minX, fittedGradient * minX + fittedIntercept, maxX, fittedGradient * maxX + fittedIntercept);
        fittedLine.SetLineColor(kRed);
        fittedLine.Draw("SAME");

        alphaGraph->SetMarkerStyle(kFullCircle);
        alphaGraph->SetMarkerColor(kBlue);
        alphaGraph->Draw("P SAME");

        c1.Update();
        c1.Modified();
		c1.SaveAs("test.root");

		char step;
		std::cin>>step;
    }

    // Find line endpoints and closest points
    auto ends = findLineEndpoints(maskedHist.get(), fittedGradient, fittedIntercept);
    TVector2 alpha = closestVector(alphaEnd, ends.first, ends.second);
    TVector2 vert = closestVector(vertex, ends.first, ends.second);


	//z = -10 & +10
	double x1 = -10;
	double x2 =  44;
	double yOnLine1 = fittedGradient * x1 + fittedIntercept;
	double yOnLine2 = fittedGradient * x2 + fittedIntercept;
	TVector2 point1(x1, yOnLine1 );
	TVector2 point2(x2, yOnLine2 );


	TVector2 vertexToAlpha = alpha - vert;
	TVector2 point1ToPoint2 = point2 - point1;

	// Check if directions are aligned (dot product > 0 means same general direction)
	double dotProduct = vertexToAlpha.X() * point1ToPoint2.X() + vertexToAlpha.Y() * point1ToPoint2.Y();
	TVector2 point1_v, point2_a;
	if (dotProduct > 0) {
		point1_v = point1;  // equivalent to vertex
		point2_a = point2;  // equivalent to alpha
	} else {
		point1_v = point2;  // equivalent to vertex
		point2_a = point1;  // equivalent to alpha
	}
	TVector2 dir_v_2_a = point2 - point1;



    return std::make_tuple(vert, alpha, point1_v,point2_a);
}







std::pair<TVector2, TVector2> FindMostSeparatedPixels(const std::shared_ptr<TH2D>& hist) {
    if (!hist || hist->GetEntries() < 2) {
        return std::make_pair(TVector2(), TVector2());
    }

    std::vector<TVector2> nonZeroPixels;
    
    // Collect non-zero pixels
    for (int x = 1; x <= hist->GetNbinsX(); ++x) {
        for (int y = 1; y <= hist->GetNbinsY(); ++y) {
            if (hist->GetBinContent(x, y) > 0) {
                nonZeroPixels.emplace_back(
                    hist->GetXaxis()->GetBinCenter(x), 
                    hist->GetYaxis()->GetBinCenter(y)
                );
            }
        }
    }

    // If less than 2 non-zero pixels, return default
    if (nonZeroPixels.size() < 2) {
        return std::make_pair(TVector2(), TVector2());
    }

    // Find the two most separated pixels
    double maxDistance = -1;
    TVector2 end1, end2;

    for (size_t i = 0; i < nonZeroPixels.size() - 1; ++i) {
        for (size_t j = i + 1; j < nonZeroPixels.size(); ++j) {
            double distance = (nonZeroPixels[j] - nonZeroPixels[i]).Mod();
            
            if (distance > maxDistance) {
                maxDistance = distance;
                end1 = nonZeroPixels[i];
                end2 = nonZeroPixels[j];
            }
        }
    }

    return std::make_pair(end1, end2);
}



/////////////////////
/////////////////////



std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3> getCar2p(

	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>  one,
	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>  two,
	
	std::shared_ptr<EventTPC> event,
	int typeOne,int typeTwo
	) {

	// in: one/two ,vert,alpha,carbon,maxima (UVW,t)
	// return: vert,alpha,carbon(x,y,z)


	//strip family one
  	TVector2 one_pV    = std::get<0>(one);
    TVector2 one_pA    = std::get<1>(one);
    TVector2 one_pC    = std::get<2>(one);

	//strip family two
  	TVector2 two_pV    = std::get<0>(two);
    TVector2 two_pA    = std::get<1>(two);
    TVector2 two_pC    = std::get<2>(two);

	TVector2 XYinMM_pV(-10000,-1000);
	TVector2 XYinMM_pA(-10000,-1000);
	TVector2 XYinMM_pC(-10000,-1000);


	event->GetGeoPtr()->GetUVWCrossPointInMM(typeOne, one_pV.Y(), 
	                                     	 typeTwo, two_pV.Y(), 
										 	 XYinMM_pV);

	event->GetGeoPtr()->GetUVWCrossPointInMM(typeOne, one_pA.Y(), 
	                                     	 typeTwo, two_pA.Y(), 
										 	 XYinMM_pA);

	event->GetGeoPtr()->GetUVWCrossPointInMM(typeOne, one_pC.Y(), 
	                                     	 typeTwo, two_pC.Y(), 
										 	 XYinMM_pC);


	TVector3    cartPV(XYinMM_pV.X(),XYinMM_pV.Y(), (one_pV.X() + two_pV.X() )/2.0)	;						 
	TVector3    cartPA(XYinMM_pA.X(),XYinMM_pA.Y(), (one_pA.X() + two_pA.X() )/2.0)	;						 
	TVector3    cartPC(XYinMM_pC.X(),XYinMM_pC.Y(), (one_pC.X() + two_pC.X() )/2.0)	;	
	
	////////////////
	////////////////
	////////////////

	// z = -10 & +10
  	TVector2 one_pV_dir    = std::get<4>(one);
    TVector2 one_pA_dir    = std::get<5>(one);


  	TVector2 two_pV_dir    = std::get<4>(two);
    TVector2 two_pA_dir    = std::get<5>(two);

	TVector2 XYinMM_pV_dir(-10000,-1000);
	TVector2 XYinMM_pA_dir(-10000,-1000);

	event->GetGeoPtr()->GetUVWCrossPointInMM(typeOne, one_pV_dir.Y(), 
	                                     	 typeTwo, two_pV_dir.Y(), 
										 	 XYinMM_pV_dir);

	event->GetGeoPtr()->GetUVWCrossPointInMM(typeOne, one_pA_dir.Y(), 
	                                     	 typeTwo, two_pA_dir.Y(), 
										 	 XYinMM_pA_dir);


	TVector3    cartPV_dir(XYinMM_pV_dir.X(),XYinMM_pV_dir.Y(), (one_pV_dir.X() + two_pV_dir.X() )/2.0)	;						 
	TVector3    cartPA_dir(XYinMM_pA_dir.X(),XYinMM_pA_dir.Y(), (one_pA_dir.X() + two_pA_dir.X() )/2.0)	;						 

	//TVector3 dir =  cartPA_dir - cartPV_dir;
	//std::cout << cartPV_dir.Theta()  *TMath::RadToDeg()  << " , " <<cartPV_dir.Phi()*TMath::RadToDeg() << std::endl;
	//std::cout << cartPA_dir.Theta()  *TMath::RadToDeg()  << " , " <<cartPA_dir.Phi()*TMath::RadToDeg() << std::endl;
	//std::cout << one_pV_dir.X() << " | "<<two_pV_dir.Y()<<std::endl;//" , "<<one_pV_dir.Z()<<std::endl;
	//std::cout << one_pA_dir.X() << " | "<<two_pA_dir.Y()<<std::endl;//" , "<<one_pA_dir.Z()<<std::endl;

    return std::make_tuple(
     cartPV,
	cartPA,
	cartPC,
	
	cartPV_dir,
	cartPA_dir

    );

}






/////////////////////
/////////////////////




std::tuple<
    std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3 >, // UV_Cart
    std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3 >, // UW_Cart
    std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3 >  // VW_Cart
>  
 get2pxyz(

	// vertex, alpha, carbon, minima
	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>  U,
	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>  V,
	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>  W,
	std::shared_ptr<EventTPC> event){


	// Vertex,A,C for each combination
	std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3> UV_Cart_2p = std::make_tuple(TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6));
	std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3> UW_Cart_2p = std::make_tuple(TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6));
	std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3> VW_Cart_2p = std::make_tuple(TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6), TVector3(-12345.6, -12345.6,-12345.6));



	UV_Cart_2p = getCar2p(U,V,event, definitions::projection_type::DIR_U, definitions::projection_type::DIR_V);
	UW_Cart_2p = getCar2p(U,W,event, definitions::projection_type::DIR_U, definitions::projection_type::DIR_W);
	VW_Cart_2p = getCar2p(V,W,event, definitions::projection_type::DIR_V, definitions::projection_type::DIR_W);


 
    return std::make_tuple(UV_Cart_2p, UW_Cart_2p, VW_Cart_2p);

}













std::tuple<TVector2, TVector2, TVector2, TVector2,TVector2,TVector2> findImprovedMinima4(const std::shared_ptr<TH2D>& hist,
	TRandom3& rand2,double &chi2Pdof1, bool& trackFound
	) {


	//TIME_FUNCTION;

	// old method

	auto pixels = FindMostSeparatedPixels(hist);
	TVector2 end1 = std::get<0>(pixels);
	TVector2 end2 = std::get<1>(pixels);


	auto points = definePoints(hist,end1,end2);
    TVector2 farEndpoint  = std::get<0>(points) ;
    TVector2 nearEndpoint = std::get<1>(points) ;
    TVector2 maxima       = std::get<2>(points);
	TVector2 minima =  findMinima(hist, farEndpoint, maxima );
	

	auto updatedPoints = fitAlphaEnd4(hist,farEndpoint,minima,chi2Pdof1);//,rand2,trackFound);
    TVector2 vertex    = std::get<0>(updatedPoints) ;
    TVector2 alphaEnd  = std::get<1>(updatedPoints) ;

    TVector2 p1_vert_fitDir  = std::get<2>(updatedPoints) ;
    TVector2 p2_alpha_fitDir = std::get<3>(updatedPoints) ;




	double timeWidth = findHistProperties(hist); // (mm)
	double stripWidth = 1.5 ;// (mm)

	vertex.Set(
		vertex.X() + rand2.Uniform(-0.5*timeWidth, 0.5*timeWidth),
		vertex.Y() + rand2.Uniform(-0.5*stripWidth, 0.5*stripWidth)
	);
  	alphaEnd.Set(
        alphaEnd.X() + rand2.Uniform(-0.5*timeWidth, 0.5*timeWidth),
        alphaEnd.Y() +rand2.Uniform(-0.5*stripWidth, 0.5*stripWidth)
    );
	nearEndpoint.Set(
        nearEndpoint.X() + rand2.Uniform(-0.5*timeWidth, 0.5*timeWidth),
        nearEndpoint.Y() + rand2.Uniform(-0.5*stripWidth, 0.5*stripWidth)
    );
	maxima.Set(
        maxima.X()+ rand2.Uniform(-0.5*timeWidth, 0.5*timeWidth),
        maxima.Y() + rand2.Uniform(-0.5*stripWidth, 0.5*stripWidth)
    );


	return std::make_tuple(vertex,alphaEnd,nearEndpoint,maxima , p1_vert_fitDir , p2_alpha_fitDir );
}



///////////////////////////////////////////////////
///////////////////////////////////////////////////



double getTotalCharge(std::shared_ptr<TH2D> hist){
	int nbinsX = hist->GetNbinsX();
	int nbinsY = hist->GetNbinsY();
	int x , y;
	double totalCharge = 0;

	for(x=1;x<=nbinsX;x++){
		for(y=1;y<=nbinsY;y++){
			totalCharge += hist->GetBinContent(x,y);		
		}
	}
	return totalCharge;
}

double getTotalCharge_UVW(std::tuple<std::shared_ptr<TH2D>, std::shared_ptr<TH2D>, std::shared_ptr<TH2D>> histTuple ){
	std::shared_ptr<TH2D> UHist2D = std::get<0>(histTuple);
	std::shared_ptr<TH2D> VHist2D = std::get<1>(histTuple);
	std::shared_ptr<TH2D> WHist2D = std::get<2>(histTuple);

	double totalCharge=0;
	totalCharge+=getTotalCharge(UHist2D);
	totalCharge+=getTotalCharge(VHist2D);
	totalCharge+=getTotalCharge(WHist2D);


	return totalCharge;

}


double getMaxCharge_time(std::tuple<std::shared_ptr<TH2D>, std::shared_ptr<TH2D>, std::shared_ptr<TH2D>> histTuple ){

	std::shared_ptr<TH2D> UHist2D = std::get<0>(histTuple);
	std::shared_ptr<TH2D> VHist2D = std::get<1>(histTuple);
	std::shared_ptr<TH2D> WHist2D = std::get<2>(histTuple);


	TH1D *projU = (TH1D*)UHist2D->ProjectionX(); // gets the total charge in time alone.
	TH1D *projV = (TH1D*)VHist2D->ProjectionX(); // gets the total charge in time alone.
	TH1D *projW = (TH1D*)WHist2D->ProjectionX(); // gets the total charge in time alone.


	TH1D* clone = (TH1D*)projU->Clone();
	clone->SetDirectory(nullptr); // [PORT-10] detach before Clear() renames it (crash in ROOT 6.34)
	clone->Reset();
	clone->Clear();


	int nBins = projV->GetNbinsX();

	for(int i = 1; i<=nBins; i++){

		double u = projU->GetBinContent(i);
		double v = projV->GetBinContent(i);
		double w = projW->GetBinContent(i);

		clone->SetBinContent(i,u+v+w);
	}

	double maxCharge = clone->GetMaximum();

	delete clone;
	delete projU;
	delete projV;
	delete projW;


	return maxCharge;
}





int removeSmallIslands(std::shared_ptr<TH2D> hist, double threshold) {

    if (!hist) return -100;  // Check if histogram is valid

  	double max = hist->GetMaximum();
	double mean = hist->GetMean();
	double stdDev = hist->GetStdDev();
	threshold = threshold*max;// mean + 2.5*stdDev;


  	std::vector<std::vector<std::pair<int, int>>> islands;
  
  	// Loop through histogram bins
	for (int x = 1; x < hist->GetNbinsX()+1; x++) {
    	for (int y = 1; y < hist->GetNbinsY()+1; y++) {
      		if (hist->GetBinContent(x, y) > threshold) {
        		// Search surrounding bins for island
        		std::vector<std::pair<int, int>> island;
        		findIsland(hist, x, y, threshold, island);
        		// Add island to list if not empty
        		if (!island.empty()) islands.push_back(island);
        	
      		}
    	}
  	}
    if (islands.empty()){
	std::cout << "CAUGHT NO ISLANDS"<<std::endl;
	return -100;	
	}  	// Sort islands by size
  	std::sort(islands.begin(), islands.end(), [](const auto& a, const auto& b) {
      return a.size() < b.size();
    });

  	// Remove all but the largest island
  	if (islands.size() > 1) {islands.erase(islands.begin(), islands.end()-1);}

  	// Clear bins not in the largest island
  	for (int x = 1; x < hist->GetNbinsX()+1; x++) {
    	for (int y = 1; y < hist->GetNbinsY()+1; y++) {
    
      		bool inIsland = false;
      		for (auto& p : islands[0]) {
        		if (p.first == x && p.second == y) {
          			inIsland = true;
          			break;
        		}
      		}
    		if (!inIsland) hist->SetBinContent(x, y, 0);
		}
  	}
return 0;
}

//////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////

void findIsland(std::shared_ptr<TH2D> hist, int x, int y, 
                double threshold, std::vector<std::pair<int,int>>& island) {
                 
  // Check if bin already visited
  if (hist->GetBinContent(x, y) <= threshold) return;
  
  // Add bin to island  
  island.push_back({x, y});
  
  // Set bin value negative to mark as visited
  hist->SetBinContent(x, y, -1);

  // Search surrounding bins  
  if (x > 0) findIsland(hist, x-1, y, threshold, island);
  if (y > 0) findIsland(hist, x, y-1, threshold, island);
  if (x < hist->GetNbinsX()-1) findIsland(hist, x+1, y, threshold, island);
  if (y < hist->GetNbinsY()-1) findIsland(hist, x, y+1, threshold, island);
}



void applyMask(std::shared_ptr<TH2D> hist, std::shared_ptr<TH2D> mask) {

  // Loop through original histogram
  for (int x = 1; x < hist->GetNbinsX()+1; x++) {
    for (int y = 1; y < hist->GetNbinsY()+1; y++) {
    
      // Check mask value
      double maskVal = mask->GetBinContent(x, y);
      
      if (maskVal == -1) {
        // Keep original bin value
      } else {
        // Set bin to zero
        hist->SetBinContent(x, y, 0);
      }
    }
  }

}






std::tuple<std::shared_ptr<TH2D>, std::shared_ptr<TH2D>, std::shared_ptr<TH2D>> 
processHistograms(std::shared_ptr<TH2D> UHist2D_mask,
                  std::shared_ptr<TH2D> VHist2D_mask, 
                  std::shared_ptr<TH2D> WHist2D_mask,
				  double percentageThresh, int& check) {


	//int Xfactor = 10;
	//int Yfactor = 4;
//


	applyThreshold(UHist2D_mask);
	applyThreshold(VHist2D_mask);
	applyThreshold(WHist2D_mask);


	// Clone histograms for normalized result
	std::shared_ptr<TH2D> UHist2D_norm = std::make_shared<TH2D>(*(static_cast<TH2D*>(UHist2D_mask->Clone())));
	std::shared_ptr<TH2D> VHist2D_norm = std::make_shared<TH2D>(*(static_cast<TH2D*>(VHist2D_mask->Clone())));
	std::shared_ptr<TH2D> WHist2D_norm = std::make_shared<TH2D>(*(static_cast<TH2D*>(WHist2D_mask->Clone())));

	
	int a = removeSmallIslands(UHist2D_mask,percentageThresh);
 	applyMask(UHist2D_norm,UHist2D_mask);
 	if(a==-100)check=a;

    int b = removeSmallIslands(VHist2D_mask,percentageThresh);
 	applyMask(VHist2D_norm,VHist2D_mask);
 	if(b==-100)check=b;
 	
	int c = removeSmallIslands(WHist2D_mask,percentageThresh);
 	applyMask(WHist2D_norm,WHist2D_mask);
 	if(c==-100)check=c;


	//WHist2D_norm->ProjectionX()->SaveAs("WHist2D_norm.root");

  return std::make_tuple(UHist2D_norm, VHist2D_norm, WHist2D_norm);
}


//////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////





// Helper function to calculate distance



////////////////////////////////////
////////////////////////////////////



#include <TFitResult.h>




double calculateDistance(double x1, double y1, double z1, double x2, double y2, double z2) {
	//std::cout<<x2<<" , "<<x1<<std::endl;
	//std::cout<<y2<<" , "<<y1<<std::endl;
	//std::cout<<z2<<" , "<<z1<<std::endl;
	
	return sqrt(pow(x2 - x1, 2) + pow(y2 - y1, 2) + pow(z2 - z1, 2));
}






std::tuple<TLine, TLine, TLine, TLine, TLine, TLine>
 reProject(TVector3 alpha, TVector3 carbon, TVector3 vertex,std::shared_ptr<EventTPC> event){




	bool flag;

		double u_vertex=  event->GetGeoPtr()->Cartesian2posUVW( vertex.X() , vertex.Y() ,  definitions::projection_type::DIR_U,flag);
		double u_long  =  event->GetGeoPtr()->Cartesian2posUVW(  alpha.X() , alpha.Y()     ,  definitions::projection_type::DIR_U,flag);
		double u_short =  event->GetGeoPtr()->Cartesian2posUVW(  carbon.X() , carbon.Y()   ,  definitions::projection_type::DIR_U,flag);

		double v_vertex=	 event->GetGeoPtr()->Cartesian2posUVW( vertex.X() , vertex.Y()  ,  definitions::projection_type::DIR_V,flag);
		double v_long  =	 event->GetGeoPtr()->Cartesian2posUVW(  alpha.X() , alpha.Y()      ,  definitions::projection_type::DIR_V,flag);
		double v_short =	 event->GetGeoPtr()->Cartesian2posUVW(  carbon.X() , carbon.Y()    ,  definitions::projection_type::DIR_V,flag);

		double w_vertex= event->GetGeoPtr()->Cartesian2posUVW( vertex.X() , vertex.Y()  ,  definitions::projection_type::DIR_W,flag);
		double w_long  =	 event->GetGeoPtr()->Cartesian2posUVW(  alpha.X() , alpha.Y()     ,  definitions::projection_type::DIR_W,flag);
		double w_short =	 event->GetGeoPtr()->Cartesian2posUVW(  carbon.X() , carbon.Y()   ,  definitions::projection_type::DIR_W,flag);



			
	TLine lineU_short(vertex.Z(), u_vertex, carbon.Z(), u_short);
	TLine lineU_long (vertex.Z(), u_vertex, alpha.Z(),  u_long);

	TLine lineV_short(vertex.Z(), v_vertex, carbon.Z(), v_short);
	TLine lineV_long (vertex.Z(), v_vertex, alpha.Z(),  v_long);

	TLine lineW_short(vertex.Z(), w_vertex, carbon.Z(), w_short);
	TLine lineW_long (vertex.Z(), w_vertex, alpha.Z(),  w_long);

	return std::make_tuple(lineU_short, lineU_long, lineV_short, lineV_long, lineW_short, lineW_long);
}




















int main(int argc, char **argv) {


	boost::program_options::variables_map varMap = parseCmdLineArgs(argc, argv);
	boost::property_tree::ptree tree;
	if(argc<2){ // [PORT-8] was argc<1 (never true)
		std::cout<<" Usage: tpcGUI config.json"<<std::endl;
		return 0;
	}else {
		std::cout<<"Using configFileName: "<<argv[1]<<std::endl;
		boost::property_tree::read_json(argv[1], tree);
	}

	if (varMap.count("dataFile")) {tree.put("dataFile",varMap["dataFile"].as<std::string>());}
	if (varMap.count("draw")) {tree.put("draw",varMap["draw"].as<bool>());}
	if (varMap.count("removePedestal")) {tree.put("removePedestal",varMap["removePedestal"].as<bool>());}
	if (varMap.count("geometryFile")) {tree.put("geometryFile",varMap["geometryFile"].as<std::string>());}
	if (varMap.count("outputName")) {tree.put("outputName",varMap["outputName"].as<std::string>());}
	if (varMap.count("seed")) {tree.put("seed",varMap["seed"].as<unsigned int>());} // [PORT-7]
	// [PORT-6] nested keys of the current TPCReco configuration files
	if (!tree.count("dataFile") && tree.get_optional<std::string>("input.dataFile")) {tree.put("dataFile",tree.get<std::string>("input.dataFile"));}
	if (!tree.count("geometryFile") && tree.get_optional<std::string>("input.geometryFile")) {tree.put("geometryFile",tree.get<std::string>("input.geometryFile"));}
     
        std::string dataFileName = tree.get("dataFile","");
	std::string geometryFileName = tree.get("geometryFile","");
	
        std::string outputName = tree.get("outputName","");


	bool draw = tree.get<bool>("draw",false);
        std::cout << " DRAW == "<<std::endl;



	std::shared_ptr<EventSourceGRAW> myEventSource = std::make_shared<EventSourceMultiGRAW>(geometryFileName);
	myEventSource->getEventFilter().setConditions(tree);
	myEventSource->loadDataFile(dataFileName);
	std::cout << dataFileName << std::endl;
	std::cout << geometryFileName << std::endl;
	// [PORT-5] setRemovePedestal(true) does not exist any more: removal is the key "remove" of the
	//          pedestal block. The old code forced it ON. Missing block: TPCReco defaults (allowedOptions.json).
	boost::property_tree::ptree pedestalConfig;
	if(tree.find("pedestal")!=tree.not_found()) pedestalConfig = tree.find("pedestal")->second;
	else {
		pedestalConfig.put("minPedestalCell", 5);
		pedestalConfig.put("maxPedestalCell", 25);
		pedestalConfig.put("minSignalCell", 5);
		pedestalConfig.put("maxSignalCell", 506);
		std::cout<<"No \"pedestal\" block in the config: TPCReco defaults used."<<std::endl;
	}
	pedestalConfig.put("remove", true);
	myEventSource->configurePedestal(pedestalConfig);
	myEventSource->getEventFilter().setConditions(tree);

	//dynamic_cast<EventSourceGRAW*>(myEventSource.get())->setRemovePedestal(true); // [PORT-5] see configurePedestal() above
	TApplication application("",nullptr,nullptr);
	std::cout<<"File with "<<myEventSource->numberOfEvents()<<" frames loaded."<<std::endl; // [PORT-4]
	//std::cout << "chunkNo = "<<chunkNo<<std::endl;
	UInt_t seed = tree.get<unsigned int>("seed", 0); // [PORT-7]
	if(seed==0) seed = time(NULL);                    // [PORT-7] original behaviour
	std::cout << "TRandom3 seed = " << seed << std::endl;
	int status = mainloop(myEventSource, outputName,draw, seed); // [PORT-7]








    return 0; // [PORT-9] was "return 1" (= failure for the run script)
}







std::tuple<TGraph*,TGraph*,TGraph*,TGraph*>  getPoints( const std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>& points) {


    TVector2 vertexPos = std::get<0>(points);
    TVector2 alphaEnd = std::get<1>(points);
    TVector2 carbonEnd = std::get<2>(points);
    TVector2 maxima = std::get<3>(points);

    TGraph* graphV = new TGraph(1);
    TGraph* graphA = new TGraph(1);
    TGraph* graphC = new TGraph(1);
    TGraph* graphM = new TGraph(1);
    graphV->SetPoint(0, vertexPos.X(), vertexPos.Y());
    graphA->SetPoint(0, alphaEnd.X(), alphaEnd.Y());
    graphC->SetPoint(0, carbonEnd.X(), carbonEnd.Y());
    graphM->SetPoint(0, maxima.X(), maxima.Y());

    // Set styles for the points
    graphV->SetMarkerStyle(2); // Set marker style
    graphV->SetMarkerSize(1.5); // Set marker size
    graphV->SetMarkerColor(kRed); // Set marker color

    graphA->SetMarkerStyle(2); // Set marker style
    graphA->SetMarkerSize(1.5); // Set marker size
    graphA->SetMarkerColor(kMagenta); // Set marker color

    graphC->SetMarkerStyle(2); // Set marker style
    graphC->SetMarkerSize(1.5); // Set marker size
    graphC->SetMarkerColor(kBlue); // Set marker color

    graphM->SetMarkerStyle(2); // Set marker style
    graphM->SetMarkerSize(1.5); // Set marker size
    graphM->SetMarkerColor(kBlack); // Set marker color


  return std::make_tuple(graphV, graphA, graphC,graphM);
}



std::vector<double>  chargeDistribution(std::shared_ptr<TH2D> hist, std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2>  points) {
   
   TVector2 midpoint = std::get<0>(points);

	TVector2 end1 = std::get<1>(points); //alphaEnd
    TVector2 end2 = std::get<2>(points); //carbonEnd



    // Calculate the direction vector of the line
    TVector2 lineVec = end2 - end1; // alpha  ----> carbon 
    TVector2 unitVec = lineVec.Unit();

    //TVector2 perpVec(-unitVec.Y(), unitVec.X());
    TVector2 parVec(unitVec.X(), unitVec.Y());

    //TH2D* leftClone = (TH2D*)hist->Clone("leftClone");
    //TH2D* rightClone = (TH2D*)hist->Clone("rightClone");
    double leftCharge = 0.0;



// stepping alpha to carbon end

    double rightCharge = 0.0;
    int nBinsX = hist->GetNbinsX();
    int nBinsY = hist->GetNbinsY();

	// 2D hist
    for (int i = 1; i <= nBinsX; ++i) {
        for (int j = 1; j <= nBinsY; ++j) {

            double x = hist->GetXaxis()->GetBinCenter(i);
            double y = hist->GetYaxis()->GetBinCenter(j);
            
			double content = hist->GetBinContent(i, j);
            TVector2 pointVec(x, y);
            
			TVector2 relativeVec = pointVec - midpoint; // midpoint(?) ---> a point in image
		
			// dot product perp vec with rel vec
            if (parVec.X() * relativeVec.X() + parVec.Y() * relativeVec.Y() > 0) 
			{
                leftCharge += content; // carbon side?
               
			    //rightClone->SetBinContent(i, j, 0);
            } else {
                rightCharge += content; // alpha side?

                //leftClone->SetBinContent(i, j, 0);
            }
        }
    }



    return {leftCharge, rightCharge};  
}









void applyThreshold(std::shared_ptr<TH2D> hist) {
    if (!hist) {
        std::cerr << "Error: Null pointer for histogram." << std::endl;
        return;
    }

    double sum = 0.0;        // Sum of the bin contents
    double count = 0.0;      // Count of bins that meet the condition

    // Calculate mean from bins where x >= 10
    for (int xBin = 11; xBin <= hist->GetNbinsX(); ++xBin) { // Start from xBin = 11
        for (int yBin = 1; yBin <= hist->GetNbinsY(); ++yBin) {
            double binContent = hist->GetBinContent(xBin, yBin);
            sum += binContent;
            count++;
        }
    }

    double mean = (count > 0) ? (sum / count) : 0.0;

    // Calculate the standard deviation
    double sumSq = 0.0; // Sum of squares of the bin contents for standard deviation
    for (int xBin = 11; xBin <= hist->GetNbinsX(); ++xBin) {
        for (int yBin = 1; yBin <= hist->GetNbinsY(); ++yBin) {
            double binContent = hist->GetBinContent(xBin, yBin);
            if (count > 0) {
                sumSq += (binContent - mean) * (binContent - mean);
            }
        }
    }

    double sigma = (count > 1) ? std::sqrt(sumSq / (count - 1)) : 0.0; // Sample standard deviation
    double threshold = mean + 2.8 * sigma;

    // Loop through the histogram bins to apply the threshold
    for (int xBin = 1; xBin <= hist->GetNbinsX(); ++xBin) {
        for (int yBin = 1; yBin <= hist->GetNbinsY(); ++yBin) {
            double binContent = hist->GetBinContent(xBin, yBin);
            if (binContent < threshold) {
                hist->SetBinContent(xBin, yBin, 0); // Set to zero if below threshold
            }
        }
    }
}





void clearROOTMemory() {


    gROOT->GetListOfSpecials()->Delete();
    gROOT->GetListOfCanvases()->Delete();
    gROOT->GetListOfFunctions()->Delete();
    gROOT->GetListOfGeometries()->Delete();
    if (gDirectory) {
        gDirectory->GetList()->Delete();
    }
	

}

double findHistProperties(std::shared_ptr<TH2D> hist){

	double binsX = hist->GetNbinsX();
	double binsY = hist->GetNbinsY();

	double contentX1 = hist->GetXaxis()->GetBinCenter(1);
	double contentX2 = hist->GetXaxis()->GetBinCenter(2);
	double contentY1 = hist->GetYaxis()->GetBinCenter(1);
	double contentY2 = hist->GetYaxis()->GetBinCenter(2);

	bool debug = false;
	if(debug){
		std::cout <<" ************************************* "<<std::endl;
		std::cout <<" ************************************* "<<std::endl;
		std::cout <<" nbinsX = " << binsX  << std::endl;
		std::cout <<" nbinsY = " << binsY  << std::endl;
		std::cout <<" bin step time = " << contentX2-contentX1  << std::endl;
		std::cout <<" bin step strip = " << contentY2-contentY1  << std::endl;
		double pedestalCut = hist->GetXaxis()->GetBinCenter(25+1);
		std::cout <<" pedetal in mm = " << pedestalCut  << std::endl;
		std::cout <<" ************************************* "<<std::endl;
		std::cout <<" ************************************* "<<std::endl;
	}



	return contentX2-contentX1 ;


}


int CountNonZeroPixels(const std::shared_ptr<TH2D>& hist) {
    if (!hist) {
        return 0; // Return 0 if the histogram is invalid
    }

    int nonZeroCount = 0;

    for (int x = 1; x <= hist->GetNbinsX(); ++x) {
        for (int y = 1; y <= hist->GetNbinsY(); ++y) {
            if (hist->GetBinContent(x, y) > 0) {
                nonZeroCount++; // Increment count for non-zero pixels
            }
        }
    }

    return nonZeroCount;
}


bool HasTriggerInYRange(const std::shared_ptr<TH2D>& h, double yCenter = 65.0, double yWidth = 5.0) {
    int yBinLow  = h->GetYaxis()->FindBin(yCenter - yWidth);
    int yBinHigh = h->GetYaxis()->FindBin(yCenter + yWidth);

    int nBinsX = h->GetNbinsX();

    for (int ix = 1; ix <= nBinsX; ++ix) {
        for (int iy = yBinLow; iy <= yBinHigh; ++iy) {
            if (h->GetBinContent(ix, iy) != 0) {
                return true;
            }
        }
    }
    return false;
}

int mainloop(std::shared_ptr<EventSourceBase> myEventSource,std::string chunk_sring ,bool draw, UInt_t seed){ // [PORT-7] seed
	
	bool print = draw;
	bool drawFitPoint = true;
	bool drawFitRaw = false;

	
	std::string name =  "BATCH_";
	name+=chunk_sring;
	TFile f(name.c_str(), "RECREATE");
	TTree t("tree", "tree");



	int eventIndex;
	int eventID;
	double raw_max_charge; 
	double raw_total_charge;
	double cluster_max_charge;
	double cluster_total_charge;
	TVector3 vCarbon,vAlpha,vVertex;
	double chargeAlphaU;
	double chargeAlphaV;
	double chargeAlphaW;
	double chargeCarbonU; 
	double chargeCarbonV;
	double chargeCarbonW;
	double chi2pdof1;
	double chi2pdof2;
	double deltaTimeSec;
	double totalNumberLitPixelsU;
	double totalNumberLitPixelsV;
	double totalNumberLitPixelsW;
	bool skipped;
	bool isFlipped;

	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2> pointsU_Save;
	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2> pointsV_Save;
	std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2> pointsW_Save;
	std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3 > cart_UV_Save;
	std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3 > cart_UW_Save;
	std::tuple<TVector3, TVector3, TVector3,TVector3,TVector3 > cart_VW_Save;
	double chi2pdofU;
	double chi2pdofV;
	double chi2pdofW;
	TString selected;
	TString filename;


	t.Branch("eventIndex", &eventIndex, "eventIndex/I");
	t.Branch("eventID", &eventID, "eventID/I");
	t.Branch("raw_max_charge", &raw_max_charge, "raw_max_charge/D");
	t.Branch("raw_total_charge", &raw_total_charge, "raw_total_charge/D");
	t.Branch("cluster_max_charge", &cluster_max_charge, "cluster_max_charge/D");
	t.Branch("cluster_total_charge", &cluster_total_charge, "cluster_total_charge/D");
	t.Branch("vCarbon", &vCarbon);//// DET
	t.Branch("vAlpha", &vAlpha);//// DET
	t.Branch("vVertex", &vVertex);  //// DET
	t.Branch("chi2pdof1", &chi2pdof1,"chi2pdof1/D");  //// DET
	t.Branch("chi2pdof2", &chi2pdof2,"chi2pdof2/D");  //// DET
	t.Branch("chargeAlphaU", &chargeAlphaU  ,"chargeAlphaU/D");  //// DET
	t.Branch("chargeAlphaV", &chargeAlphaV  ,"chargeAlphaV/D");  //// DET
	t.Branch("chargeAlphaW", &chargeAlphaW  ,"chargeAlphaW/D");  //// DET
	t.Branch("chargeCarbonU", &chargeCarbonU,"chargeCarbonU/D");  //// DET
	t.Branch("chargeCarbonV", &chargeCarbonV,"chargeCarbonV/D");  //// DET
	t.Branch("chargeCarbonW", &chargeCarbonW,"chargeCarbonW/D");  //// DET
	t.Branch("deltaTimeSec", &deltaTimeSec,"deltaTimeSec/D");  //// DET
	t.Branch("totalNumberLitPixelsU", &totalNumberLitPixelsU,"totalNumberLitPixelsU/D");  //// DET
	t.Branch("totalNumberLitPixelsV", &totalNumberLitPixelsV,"totalNumberLitPixelsV/D");  //// DET
	t.Branch("totalNumberLitPixelsW", &totalNumberLitPixelsW,"totalNumberLitPixelsW/D");  //// DET
	t.Branch("pointsU_Save", &pointsU_Save);
	t.Branch("pointsV_Save", &pointsV_Save);
	t.Branch("pointsW_Save", &pointsW_Save);
	t.Branch("cart_UV_Save", &cart_UV_Save);
	t.Branch("cart_UW_Save", &cart_UW_Save);
	t.Branch("skipped", &skipped,"skipped/O");  //// DET
	t.Branch("chi2pdofU", &chi2pdofU,"chi2pdofU/D");  //// DET
	t.Branch("chi2pdofV", &chi2pdofV,"chi2pdofV/D");  //// DET
	t.Branch("chi2pdofW", &chi2pdofW,"chi2pdofW/D");  //// DET
	t.Branch("selected", &selected);//,"selected");  //// DET
	t.Branch("filename", &filename);//,"selected");  //// DET


	bool trackFoundU = true; 
	bool trackFoundV = true; 
	bool trackFoundW = true; 
	t.Branch("trackFoundU", &trackFoundU,"trackFoundU/O");  //// DET
	t.Branch("trackFoundV", &trackFoundV,"trackFoundV/O");  //// DET
	t.Branch("trackFoundW", &trackFoundW,"trackFoundW/O");  //// DET
	

       bool beam_trigger_65_5=false;
       //t.Branch("beamtrigger_65_5", &beam_trigger_65_5,"beamtrigger_65_5/O");  //// DET


	long runId_saved;
    t.Branch("runId_saved", &runId_saved, "runId_saved/L");
    	
	// to check if event was flipped
    t.Branch("isFlipped", &isFlipped, "isFlipped/O");




	int nEntries = myEventSource->numberOfEvents(); // [PORT-4]
	TCanvas *canvas1 = new TCanvas("canvas1","canvas1",1200,1000);
	canvas1->Divide(3,2);
	TRandom3 rand2(seed); // [PORT-7] was rand2(time(NULL)); seed = time(NULL) unless --seed is given




	double integratedRunTimeSec=0.0;
	bool isFirst=true;
	const double max_interval_sec=1000;

	for (int ii=0;ii<nEntries;ii++) {


		int iEntry = ii; 

		// INIT//

		filename = name;
		trackFoundU=true;
		trackFoundV=true;
		trackFoundW=true;

		chi2pdofU= -999.9;
		chi2pdofV= -999.9;
		chi2pdofW= -999.9;

		eventIndex = -1;
		eventID = -1;

		raw_max_charge       = -12345.6; 
		raw_total_charge     = -12345.6;
		cluster_max_charge   = -12345.6;
		cluster_total_charge = -12345.6;

		chargeAlphaU  =  -12345.6;
		chargeAlphaV  =  -12345.6;
		chargeAlphaW  =  -12345.6;
		chargeCarbonU =  -12345.6; 
		chargeCarbonV =  -12345.6;
		chargeCarbonW =  -12345.6;

		chi2pdof1 =  -12345.6;
		chi2pdof2 =  -12345.6;
		deltaTimeSec = -12345.6;
		totalNumberLitPixelsU =  -12345.6;
		totalNumberLitPixelsV =  -12345.6;
		totalNumberLitPixelsW =  -12345.6;

		vCarbon.SetXYZ(0, 0, 0);
		vAlpha.SetXYZ(0, 0, 0);
		vVertex.SetXYZ(0, 0, 0);

		pointsU_Save = std::make_tuple(TVector2(-12345.6, -12345.6),TVector2(-12345.6, -12345.6),TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6));
		pointsV_Save = std::make_tuple(TVector2(-12345.6, -12345.6),TVector2(-12345.6, -12345.6),TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6));
		pointsW_Save = std::make_tuple(TVector2(-12345.6, -12345.6),TVector2(-12345.6, -12345.6),TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6), TVector2(-12345.6, -12345.6));

		skipped = false;
        isFlipped = false;


        myEventSource->loadFileEntry(iEntry);
        auto event = myEventSource->getCurrentEvent();

		////////////////////////////////////////////////
		// TIME //
		auto info = event->GetEventInfo();
		auto runId = info.GetRunId();

		runId_saved = runId;

    	double unixTimeSec= std::chrono::duration_cast<std::chrono::duration<long double>>(tpcreco::eventAbsoluteTime(info).time_since_epoch()).count();
		static double last_timestamp = 0;
		if(isFirst) {
			last_timestamp=unixTimeSec;
			isFirst=false;
			std::cout << "last_timestamp = "<<last_timestamp<<std::endl;
		}
		double deltaTimeSecEVAL =(unixTimeSec	 - last_timestamp);  
		last_timestamp=unixTimeSec;	    

		////////////////////////////////////////////////
		// GET HISTS //

		std::shared_ptr<TH2D> UHist2Draw = event->get2DProjection(definitions::projection_type::DIR_TIME_U, filter_type::none, scale_type::mm);
        std::shared_ptr<TH2D> VHist2Draw = event->get2DProjection(definitions::projection_type::DIR_TIME_V, filter_type::none, scale_type::mm);
        std::shared_ptr<TH2D> WHist2Draw = event->get2DProjection(definitions::projection_type::DIR_TIME_W, filter_type::none, scale_type::mm);
		auto histTupleRaw = std::make_tuple(UHist2Draw, VHist2Draw, WHist2Draw);


		////////////////////////////////////////////////
		// CLEAN HISTS //
		
		int checkFlag = 0;
		auto histTuple  = processHistograms(UHist2Draw,VHist2Draw,WHist2Draw,0.08,checkFlag);

		if(checkFlag==-100){ // if no track found
			skipped = true;
			t.Fill();
			continue;
		}

		cluster_total_charge = getTotalCharge_UVW(histTuple);

// if(cluster_total_charge<540*1000)continue;



		std::shared_ptr<TH2D>UHist2DClean2 = std::get<0>(histTuple); 
		std::shared_ptr<TH2D>VHist2DClean2 = std::get<1>(histTuple);     
		std::shared_ptr<TH2D>WHist2DClean2 = std::get<2>(histTuple);

		////////////////////////////////////////////////
		// RECONSTRUCT //

		// vertex, alpha, carbon, maxima
		std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2> pointsU = findImprovedMinima4(UHist2DClean2,rand2,chi2pdofU,trackFoundU);
		std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2> pointsV = findImprovedMinima4(VHist2DClean2,rand2,chi2pdofV,trackFoundV);
		std::tuple<TVector2, TVector2, TVector2,TVector2,TVector2,TVector2> pointsW = findImprovedMinima4(WHist2DClean2,rand2,chi2pdofW,trackFoundW);



                beam_trigger_65_5= HasTriggerInYRange(UHist2DClean2,65.0,5.0);
                std::cout << "beamtrig = "<<beam_trigger_65_5<<std::endl;

		if(print){
			// U plane points
			auto g0U = std::get<0>(pointsU);
			auto g1U = std::get<1>(pointsU);
			auto g2U = std::get<2>(pointsU);
			auto g3U = std::get<3>(pointsU);

			std::cout << "U Plane Points:" << std::endl;
			std::cout << "  Point 0: (" << g0U.X() << ", " << g0U.Y() << ")" << std::endl;
			std::cout << "  Point 1: (" << g1U.X() << ", " << g1U.Y() << ")" << std::endl;
			std::cout << "  Point 2: (" << g2U.X() << ", " << g2U.Y() << ")" << std::endl;
			std::cout << "  Point 3: (" << g3U.X() << ", " << g3U.Y() << ")" << std::endl;

			// V plane points
			auto g0V = std::get<0>(pointsV);
			auto g1V = std::get<1>(pointsV);
			auto g2V = std::get<2>(pointsV);
			auto g3V = std::get<3>(pointsV);

			std::cout << "V Plane Points:" << std::endl;
			std::cout << "  Point 0: (" << g0V.X() << ", " << g0V.Y() << ")" << std::endl;
			std::cout << "  Point 1: (" << g1V.X() << ", " << g1V.Y() << ")" << std::endl;
			std::cout << "  Point 2: (" << g2V.X() << ", " << g2V.Y() << ")" << std::endl;
			std::cout << "  Point 3: (" << g3V.X() << ", " << g3V.Y() << ")" << std::endl;

			// W plane points
			auto g0W = std::get<0>(pointsW);
			auto g1W = std::get<1>(pointsW);
			auto g2W = std::get<2>(pointsW);
			auto g3W = std::get<3>(pointsW);

			std::cout << "W Plane Points:" << std::endl;
			std::cout << "  Point 0: (" << g0W.X() << ", " << g0W.Y() << ")" << std::endl;
			std::cout << "  Point 1: (" << g1W.X() << ", " << g1W.Y() << ")" << std::endl;
			std::cout << "  Point 2: (" << g2W.X() << ", " << g2W.Y() << ")" << std::endl;
			std::cout << "  Point 3: (" << g3W.X() << ", " << g3W.Y() << ")" << std::endl;


			std::cout << "  " << std::endl;
                std::cout << "beamtrig = "<<beam_trigger_65_5<<std::endl;
			std::cout << "  " << std::endl;

			std::cout << "trackFoundU = "<<trackFoundU<<std::endl;
			std::cout << "trackFoundV = "<<trackFoundV<<std::endl;
			std::cout << "trackFoundW = "<<trackFoundW<<std::endl;
			std::cout << "  " << std::endl;
		
		}
		








		////////////////////////////////////////////////
		// Converte to XYZ //

		// IN points

		// check zscore for all events

		// Out tvector3 alpha, vertex, carbon


		// get cloest pair by compring z pos of each: V A C
		double distanceUV = calculateDistance(
			std::get<0>(pointsU).X() ,
			std::get<1>(pointsU).X() ,
			std::get<2>(pointsU).X() ,

			std::get<0>(pointsV).X(),
			std::get<1>(pointsV).X() ,
			std::get<2>(pointsV).X()
		);

		double distanceUW = calculateDistance(
			std::get<0>(pointsU).X() ,
			std::get<1>(pointsU).X() ,
			std::get<2>(pointsU).X() ,

			std::get<0>(pointsW).X(),
			std::get<1>(pointsW).X() ,
			std::get<2>(pointsW).X()
		);

		double distanceVW = calculateDistance(
			std::get<0>(pointsV).X() ,
			std::get<1>(pointsV).X() ,
			std::get<2>(pointsV).X() ,

			std::get<0>(pointsW).X(),
			std::get<1>(pointsW).X() ,
			std::get<2>(pointsW).X()
		);


		auto cartestian2p = get2pxyz(pointsU,pointsV,pointsW,event);
		cart_UV_Save = std::get<0>(cartestian2p);// V A C
		cart_UW_Save = std::get<1>(cartestian2p);// V A C
		cart_VW_Save = std::get<2>(cartestian2p);// V A C








		//// select //
		double minDistance = distanceUV;
		std::string closestPair = "UV";
		chi2pdof1 = chi2pdofU;
		chi2pdof2 = chi2pdofV;

		vVertex  	 = std::get<0>(cart_UV_Save); 
		auto temp_alpha   = std::get<1>(cart_UV_Save);  
		auto temp_carbon  = std::get<2>(cart_UV_Save); 


		if (distanceUW < minDistance) {
			minDistance = distanceUW;
			closestPair = "UW";
			chi2pdof1 = chi2pdofU;
			chi2pdof2 = chi2pdofW;

			vVertex  	 = std::get<0>(cart_UW_Save); 
			temp_alpha   = std::get<1>(cart_UW_Save);  
			temp_carbon  = std::get<2>(cart_UW_Save);  


		}
		if (distanceVW < minDistance) {
			minDistance = distanceVW;
			closestPair = "VW";
			chi2pdof1 = chi2pdofV;
			chi2pdof2 = chi2pdofW;

			vVertex  	 = std::get<0>(cart_VW_Save); 
			temp_alpha   = std::get<1>(cart_VW_Save);  
			temp_carbon  = std::get<2>(cart_VW_Save);  


		}

		if(print){
			std::cout << "distanceUV = "<<distanceUV<<std::endl;
			std::cout << "distanceVW = "<<distanceVW<<std::endl;
			std::cout << "distanceUW = "<<distanceUW<<std::endl;
			std::cout << "closestPair = "<<closestPair<<std::endl;

		}

		selected = closestPair;


		////////////////////////////////////////////////
		// SAVE //
		eventIndex  = iEntry ;
		eventID     = event->GetEventInfo().GetEventId() ;

		raw_max_charge       = getMaxCharge_time(histTupleRaw);
		raw_total_charge     = getTotalCharge_UVW(histTupleRaw);
		cluster_max_charge   = getMaxCharge_time(histTuple);
		cluster_total_charge = getTotalCharge_UVW(histTuple);
                
    //            if(cluster_total_charge<600*1000)continue;



		std::vector<double>  resU = chargeDistribution(UHist2DClean2,pointsU);
		chargeCarbonU = resU[0];
		chargeAlphaU  = resU[1];
		std::vector<double>  resV = chargeDistribution(VHist2DClean2,pointsV);
		chargeCarbonV = resV[0];
		chargeAlphaV  = resV[1];
		std::vector<double>  resW = chargeDistribution(WHist2DClean2,pointsW);
		chargeAlphaW  = resW[1];
		chargeCarbonW = resW[0];



		deltaTimeSec =deltaTimeSecEVAL;// (unixTimeSec	 - last_timestamp); // [s] time difference for rate measurements
		
		totalNumberLitPixelsU = CountNonZeroPixels(UHist2DClean2);
		totalNumberLitPixelsV = CountNonZeroPixels(VHist2DClean2);
		totalNumberLitPixelsW = CountNonZeroPixels(WHist2DClean2);

		

		double mag_alpha  = (temp_alpha-vVertex).Mag();
		double mag_carbon = (temp_carbon-vVertex).Mag();
		isFlipped = (mag_carbon> mag_alpha); // [PORT-3] missing ";"
		//if(mag_carbon>mag_alpha){ #before implemanting isFlipped
		if(isFlipped){
			vCarbon = temp_alpha;
			vAlpha  = temp_carbon;
		}else{
			vCarbon = temp_carbon;
			vAlpha  = temp_alpha;
		}
		

		pointsU_Save = pointsU;
		pointsV_Save = pointsV;
		pointsW_Save = pointsW;

		t.Fill();
		if (ii % 200 == 0) { 
        	t.FlushBaskets();
   	 	}


		////////////////////////////////////////////////
		// PRINT //


		if (print){
			std::cout << std::endl;
			std::cout << "eventIndex = " << eventIndex <<std::endl;
			std::cout << "eventID = " << eventID <<std::endl;
			std::cout << "runId_saved = "<<runId_saved<<std::endl;

			std::cout <<"raw_max_charge       = " <<raw_max_charge      <<std::endl;
			std::cout <<"raw_total_charge     = " <<raw_total_charge    <<std::endl;
			std::cout <<"cluster_max_charge   = " <<cluster_max_charge  <<std::endl;
			std::cout <<"cluster_total_charge = " <<cluster_total_charge<<std::endl;

			std::cout << "chargeCarbonU = "<<chargeCarbonU<<std::endl;
			std::cout << "chargeAlphaU = "<<chargeAlphaU<<std::endl;
			std::cout << "chargeCarbonV = "<<chargeCarbonV<<std::endl;
			std::cout << "chargeAlphaV = "<<chargeAlphaV<<std::endl;
			std::cout << "chargeAlphaW = "<<chargeAlphaW<<std::endl;
			std::cout << "chargeCarbonW = "<<chargeCarbonW<<std::endl;

			std::cout << "chi2pdof1 = " << chi2pdof1<< std::endl;
			std::cout << "chi2pdof2 = " << chi2pdof2<< std::endl;

			std::cout << "deltaTimeSec = "<< deltaTimeSec << std::endl;
			std::cout << "unixTimeSec = "<< unixTimeSec << std::endl;
			std::cout << "last_timestamp = "<< last_timestamp << std::endl;
			
			std::cout << "totalNumberLitPixelsU = "<<totalNumberLitPixelsU<<std::endl;
			std::cout << "totalNumberLitPixelsV = "<<totalNumberLitPixelsV<<std::endl;
			std::cout << "totalNumberLitPixelsW = "<<totalNumberLitPixelsW<<std::endl;

			std::cout <<"vVertex = " <<vVertex.X()<< " , " <<vVertex.Y()  << " , "<<vVertex.Z() << std::endl;
			std::cout <<"vCarbon = " <<vCarbon.X()<< " , " <<vCarbon.Y()  << " , "<<vCarbon.Z() << std::endl;
			std::cout <<"vAlpha = "  <<vAlpha .X()<< " , " <<vAlpha .Y()  << " , "<<vAlpha .Z() << std::endl;


			std::cout << std::endl;
			TVector3 tangentVector 	   = vAlpha - vVertex;
			TVector3 tangentVectorBEAM;
			tangentVectorBEAM.SetX(tangentVector.Y());
			tangentVectorBEAM.SetY(-tangentVector.Z());
			tangentVectorBEAM.SetZ(-tangentVector.X());
			std::cout <<TMath::RadToDeg()* tangentVectorBEAM.Theta()  <<std::endl;
			std::cout <<TMath::RadToDeg()* tangentVectorBEAM.Phi()  <<std::endl;

			std::cout << std::endl;

			TVector3 tangentVectorIon 	   = vCarbon - vVertex;

			std::cout << "alpha Len = "<< tangentVector.Mag()<< std::endl;
			std::cout << "carb Len = "<< tangentVectorIon.Mag()<< std::endl;


		}


		////////////////////////////////////////////////
		// DRAW //



		if(draw){

			std::shared_ptr<TH2D> UHist2Draw2 = event->get2DProjection(definitions::projection_type::DIR_TIME_U, filter_type::none, scale_type::raw);
			std::shared_ptr<TH2D> VHist2Draw2 = event->get2DProjection(definitions::projection_type::DIR_TIME_V, filter_type::none, scale_type::raw);
			std::shared_ptr<TH2D> WHist2Draw2 = event->get2DProjection(definitions::projection_type::DIR_TIME_W, filter_type::none, scale_type::raw);


			canvas1->SetWindowPosition(0,0);

		

			setROI(UHist2DClean2);
			setROI(VHist2DClean2);
			setROI(WHist2DClean2);



			TLine u_short, u_long, v_short, v_long, w_short, w_long;
			std::tie(u_short, u_long, v_short, v_long, w_short, w_long) = reProject(vAlpha, vCarbon, vVertex, event);


			u_short.SetLineColor(kRed);
			u_long.SetLineColor(kGreen);
			v_short.SetLineColor(kRed);
			v_long.SetLineColor(kGreen);
			w_short.SetLineColor(kRed);
			w_long.SetLineColor(kGreen);
			u_short.SetLineWidth(2);
			v_short.SetLineWidth(2);
			w_short.SetLineWidth(2);
			u_long.SetLineWidth(2);
			v_long.SetLineWidth(2);
			w_long.SetLineWidth(2);


			
			auto graphU = getPoints( pointsU);
			auto graphV =  getPoints( pointsV);
			auto graphW =  getPoints( pointsW);


			canvas1->cd(1);
			UHist2DClean2->Draw("colz21");
			auto g0  = std::get<0>(graphU); 
			auto g1  = std::get<1>(graphU); 
			auto g2  = std::get<2>(graphU); 
			auto gf4  = std::get<3>(graphU); 
			
			if(drawFitPoint){
				g0->Draw("P same");
				g1->Draw("P same");
				g2->Draw("P same");
				gf4->Draw("P same");
				u_short.Draw("same");
				u_long.Draw("same");
			}

			canvas1->cd(2);
			VHist2DClean2->Draw("colz21");
			auto g3  = std::get<0>(graphV); 
			auto g4  = std::get<1>(graphV); 
			auto g5  = std::get<2>(graphV); 
						if(drawFitPoint){

			g3->Draw("P same");
			g4->Draw("P same");
			g5->Draw("P same");
							v_short.Draw("same");
				v_long.Draw("same");

						}
			canvas1->cd(3);



			WHist2DClean2->Draw("colz21");
			auto g6  = std::get<0>(graphW); 
			auto g7  = std::get<1>(graphW); 
			auto g8  = std::get<2>(graphW); 
						if(drawFitPoint){

			g6->Draw("P same");
			g7->Draw("P same");
			g8->Draw("P same");
						w_short.Draw("same");
				w_long.Draw("same");

						}


				canvas1->cd(4);
				UHist2DClean2->ProjectionX()->Draw("colz21");
				canvas1->cd(5);
				VHist2DClean2->ProjectionX()->Draw("colz21");
				canvas1->cd(6);
				WHist2DClean2->ProjectionX()->Draw("colz21");


			canvas1->Modified();
			canvas1->Update();

			char step;
			std::cout<<"Step forward? y/n"<<std::endl;
			std::cin>>step;
			if(step=='n')return  0;
			if(step=='s'){
				TString filename = TString::Format("evt%d.root", iEntry);
				TFile *outputFile = new TFile(filename, "RECREATE");
				UHist2DClean2->Write("UHist2DClean2");
				VHist2DClean2->Write("VHist2DClean2");
				WHist2DClean2->Write("WHist2DClean2");

				std::shared_ptr<TH2D> UHist2Draw2 = event->get2DProjection(definitions::projection_type::DIR_TIME_U, filter_type::none, scale_type::raw);
        		std::shared_ptr<TH2D> VHist2Draw2 = event->get2DProjection(definitions::projection_type::DIR_TIME_V, filter_type::none, scale_type::raw);
        		std::shared_ptr<TH2D> WHist2Draw2 = event->get2DProjection(definitions::projection_type::DIR_TIME_W, filter_type::none, scale_type::raw);

				UHist2Draw2->Write("UHist2Draw2");
				VHist2Draw2->Write("VHist2Draw2");
				WHist2Draw2->Write("WHist2Draw2");


				outputFile->Close();
				//return  0;
				
			}

	
		}
		


		
		
		if(!draw) 		clearROOTMemory();
		UHist2Draw.reset();
    	VHist2Draw.reset(); 
    	WHist2Draw.reset();
    	UHist2DClean2.reset();
    	VHist2DClean2.reset();
    	WHist2DClean2.reset();

	
	}

	t.Write();
    f.Close();
	return 0;
}
