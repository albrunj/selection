/*********************************
*
* test_scores.C
*
* Author: Albrun Johnson
* Email: albrjohn@iu.edu
*
* Created: Feb 16 2025
*
* Description:
* 	Find selection cuts.
*
*
***********************************/

#include <iostream>
#include <vector>
#include <numeric>
#include <iomanip>
#include <sstream>
#include <iterator>

#include "TFile.h"
#include "TTree.h"
#include "TMath.h"
#include "TString.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TAxis.h"

void draw_track_histogram(TH1F* hMuon, TH1F* hProton, TH1F* hCPi, const char* histTitle, const char* xAxisTitle, const char* outputFileName){

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", histTitle, 800, 600);
    //canvas->SetLogy(); // log-scale for y-axis

    //normalize histograms to compare shapes, since the absolute number of entries is not as important as the shape of the distribution for finding good cuts, and normalizing allows us to compare the shapes more easily
    hMuon->Scale(1.0 / hMuon->Integral(), "width");
    hProton->Scale(1.0 / hProton->Integral(), "width");
    hCPi->Scale(1.0 / hCPi->Integral(), "width");

    //get max element for axis range
    double maxMuon = hMuon->GetMaximum();
    double maxProton = hProton->GetMaximum();
    double maxCPi = hCPi->GetMaximum();
    double maxY = std::max({maxMuon, maxProton, maxCPi}) * 1.2; // add some padding to the max for better visualization


    // Draw muon histogram
    //hMuon->Scale(1.0 / hMuon->Integral(), "width");
    hMuon->SetLineColor(kBlue);
    hMuon->SetLineWidth(2);
    hMuon->SetFillStyle(0);
    hMuon->GetXaxis()->SetTitle(xAxisTitle);
    hMuon->GetYaxis()->SetTitle("Entries");
    hMuon->GetYaxis()->SetRangeUser(0, maxY);
    hMuon->Draw("hist");

    // Draw pion histogram
    //hCPi->Scale(1.0 / hCPi->Integral(), "width");
    hCPi->SetLineColor(kRed);
    hCPi->SetLineWidth(2);
    hCPi->SetFillStyle(0);
    hCPi->Draw("hist same");

    // Draw proton histogram
    //hProton->Scale(1.0 / hProton->Integral(), "width");
    hProton->SetLineColor(kGreen);
    hProton->SetLineWidth(2);
    hProton->SetFillStyle(0);
    hProton->Draw("hist same");

    //set axis titles
    //hMuon->SetTitle(histTitle);

    // Create legend
    //canvas->BuildLegend();
    TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->AddEntry(hMuon, "Muon", "l");
    legend->AddEntry(hCPi, "Charged Pion", "l");
    legend->AddEntry(hProton, "Proton", "l");
    legend->Draw();

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;

}

void draw_shower_histogram(TH1F* hPhoton, TH1F* hElectron, const char* histTitle, const char* xAxisTitle, const char* outputFileName){

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", histTitle, 800, 600);
    //canvas->SetLogy(); // log-scale for y-axis

    //normalize histograms to compare shapes, since the absolute number of entries is not as important as the shape of the distribution for finding good cuts, and normalizing allows us to compare the shapes more easily
    hPhoton->Scale(1.0 / hPhoton->Integral(), "width");
    hElectron->Scale(1.0 / hElectron->Integral(), "width");

    //get max element for axis range
    double maxPhoton = hPhoton->GetMaximum();
    double maxElectron = hElectron->GetMaximum();
    double maxY = std::max(maxPhoton, maxElectron) * 1.2; // add some padding to the max for better visualization

    // Draw electron histogram
    //hElectron->Scale(1.0 / hElectron->Integral(), "width");
    hElectron->SetLineColor(kCyan);
    hElectron->SetLineWidth(2);
    hElectron->SetFillStyle(0);
    hElectron->GetXaxis()->SetTitle(xAxisTitle);
    hElectron->GetYaxis()->SetTitle("Entries");
    hElectron->GetYaxis()->SetRangeUser(0, maxY);
    hElectron->Draw("hist");

    // Draw photon histogram
    //hPhoton->Scale(1.0 / hPhoton->Integral(), "width");
    hPhoton->SetLineColor(kRed);
    hPhoton->SetLineWidth(2);
    hPhoton->SetFillStyle(0);
    hPhoton->Draw("hist same");

    //set axis titles
    //hElectron->SetTitle(histTitle);
    

    // Create legend
    //canvas->BuildLegend();
    TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->AddEntry(hElectron, "Electron", "l");
    legend->AddEntry(hPhoton, "Photon", "l");
    legend->Draw();

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;

}

void draw_trackScore_histogram(TH1F* hMuon, TH1F* hProton, TH1F* hCPi, TH1F* hPhoton, TH1F* hElectron, const char* histTitle, const char* xAxisTitle, const char* outputFileName, bool normalize = true){

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", histTitle, 800, 600);
    //canvas->SetLogy(); // log-scale for y-axis

    //normalize histograms to compare shapes, since the absolute number of entries is not as important as the shape of the distribution for finding good cuts, and normalizing allows us to compare the shapes more easily
    if (normalize) {
        hMuon->Scale(1.0 / hMuon->Integral(), "width");
        hProton->Scale(1.0 / hProton->Integral(), "width");
        hCPi->Scale(1.0 / hCPi->Integral(), "width");
        hPhoton->Scale(1.0 / hPhoton->Integral(), "width");
        hElectron->Scale(1.0 / hElectron->Integral(), "width");
    }

    //get max element for axis range
    double maxMuon = hMuon->GetMaximum();
    double maxProton = hProton->GetMaximum();
    double maxCPi = hCPi->GetMaximum();
    double maxPhoton = hPhoton->GetMaximum();
    double maxElectron = hElectron->GetMaximum();
    double maxY = std::max({maxMuon, maxProton, maxCPi, maxPhoton, maxElectron}) * 1.2; // add some padding to the max for better visualization

    // Draw muon histogram
    hMuon->SetLineColor(kBlue);
    hMuon->SetLineWidth(2);
    hMuon->SetFillStyle(0);
    hMuon->GetXaxis()->SetTitle(xAxisTitle);
    hMuon->GetYaxis()->SetTitle("Entries");
    hMuon->GetYaxis()->SetRangeUser(0, maxY);
    hMuon->Draw("hist");

    // Draw pion histogram
    hCPi->SetLineColor(kRed);
    hCPi->SetLineWidth(2);
    hCPi->SetFillStyle(0);
    hCPi->Draw("hist same");

    // Draw proton histogram
    hProton->SetLineColor(kGreen);
    hProton->SetLineWidth(2);
    hProton->SetFillStyle(0);
    hProton->Draw("hist same");

    // Draw electron histogram
    hElectron->SetLineColor(kBlack);
    hElectron->SetLineWidth(2);
    hElectron->SetFillStyle(0);
    hElectron->Draw("hist same");

    // Draw photon histogram
    hPhoton->SetLineColor(kOrange);
    hPhoton->SetLineWidth(2);
    hPhoton->SetFillStyle(0);
    hPhoton->Draw("hist same");

    //set axis titles
    //hMuon->SetTitle(histTitle);
    

    // Create legend
    //canvas->BuildLegend();
    TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->AddEntry(hMuon, "Muon", "l");
    legend->AddEntry(hCPi, "Charged Pion", "l");
    legend->AddEntry(hProton, "Proton", "l");
    legend->AddEntry(hElectron, "Electron", "l");
    legend->AddEntry(hPhoton, "Photon", "l");
    legend->Draw();

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;

}

void draw_shrScore_histogram(TH1F* hMuon, TH1F* hProton, TH1F* hCPi, TH1F* hPhoton, TH1F* hElectron, const char* histTitle, const char* xAxisTitle, const char* outputFileName, bool normalize = true){

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", histTitle, 800, 600);
    //canvas->SetLogy(); // log-scale for y-axis

    //normalize histograms to compare shapes, since the absolute number of entries is not as important as the shape of the distribution for finding good cuts, and normalizing allows us to compare the shapes more easily
    if (normalize) {
        hMuon->Scale(1.0 / hMuon->Integral(), "width");
        hProton->Scale(1.0 / hProton->Integral(), "width");
        hCPi->Scale(1.0 / hCPi->Integral(), "width");
        hPhoton->Scale(1.0 / hPhoton->Integral(), "width");
        hElectron->Scale(1.0 / hElectron->Integral(), "width");
    }

    //get max element for axis range
    double maxMuon = hMuon->GetMaximum();
    double maxProton = hProton->GetMaximum();
    double maxCPi = hCPi->GetMaximum();
    double maxPhoton = hPhoton->GetMaximum();
    double maxElectron = hElectron->GetMaximum();
    double maxY = std::max({maxPhoton, maxElectron}) * 1.2; // add some padding to the max for better visualization

    // Draw muon histogram
    hMuon->SetLineColor(kBlue);
    hMuon->SetLineWidth(2);
    hMuon->SetFillStyle(0);
    hMuon->GetXaxis()->SetTitle(xAxisTitle);
    hMuon->GetYaxis()->SetTitle("Entries");
    hMuon->GetYaxis()->SetRangeUser(0, maxY);
    hMuon->Draw("hist");

    // Draw pion histogram
    hCPi->SetLineColor(kRed);
    hCPi->SetLineWidth(2);
    hCPi->SetFillStyle(0);
    hCPi->Draw("hist same");

    // Draw proton histogram
    hProton->SetLineColor(kGreen);
    hProton->SetLineWidth(2);
    hProton->SetFillStyle(0);
    hProton->Draw("hist same");

    // Draw electron histogram
    hElectron->SetLineColor(kBlack);
    hElectron->SetLineWidth(2);
    hElectron->SetFillStyle(0);
    hElectron->Draw("hist same");

    // Draw photon histogram
    hPhoton->SetLineColor(kOrange);
    hPhoton->SetLineWidth(2);
    hPhoton->SetFillStyle(0);
    hPhoton->Draw("hist same");

    //set axis titles
    //hMuon->SetTitle(histTitle);
    

    // Create legend
    //canvas->BuildLegend();
    TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->AddEntry(hMuon, "Muon", "l");
    legend->AddEntry(hCPi, "Charged Pion", "l");
    legend->AddEntry(hProton, "Proton", "l");
    legend->AddEntry(hElectron, "Electron", "l");
    legend->AddEntry(hPhoton, "Photon", "l");
    legend->Draw();

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;

}


void test_scores (const char* inputFileName, const char* inputDirectoryName = "nuselection", const char* inputTreeName = "NeutrinoSelectionFilter",
                    const char* lanternDirectoryName = "lantern", const char* lanternTreeName = "EventTree", const char* wirecellDirectoryName = "wcpselection", const char* wirecellTreeName1 = "T_PFeval",
                    const char* wirecellTreeName2 = "T_eval", const char* wirecellTreeName3 = "T_pot", const char* wirecellTreeName4 = "T_KINEvars", const char* wirecellTreeName5 = "T_spacepoints") {
    
    // General plotting options
    gStyle->SetOptTitle(0);
    gStyle->SetOptStat(0);
    // Set canvas margins
    gStyle->SetPadLeftMargin(0.12);
    gStyle->SetPadRightMargin(0.05);
    gStyle->SetPadBottomMargin(0.12);
    gStyle->SetPadTopMargin(0.08);
    // Title and label sizes
    gStyle->SetTitleSize(0.045, "XY");
    gStyle->SetLabelSize(0.04, "XY");
    gStyle->SetTitleOffset(1.2, "Y");
    // Use better fonts
    gStyle->SetTextFont(42);
    gStyle->SetLabelFont(42, "XY");
    gStyle->SetTitleFont(42, "XY");


    // open file
    TFile* inputFile = TFile::Open(inputFileName, "READ");
    if (!inputFile || inputFile->IsZombie()) {
        std::cerr << "Error: Could not open file " << inputFileName << std::endl;
        return;
    }
    
    // get directory
    TDirectory* inputDir = (TDirectory*)inputFile->Get(inputDirectoryName);
    if (!inputDir){
        std::cerr << "Error: Could not find directory " << inputDirectoryName << std::endl;
        return;
    }
    
    
    // get analysis tree
    TTree* inputTree = (TTree*)inputDir->Get(inputTreeName);
    if (!inputTree){
        std::cerr << "Error: Could not find TTree " << inputTreeName << std::endl;
        return;
    }

    //get lantern directory
    TDirectory* lanternDir = (TDirectory*)inputFile->Get(lanternDirectoryName);
    if (!lanternDir){
        std::cerr << "Error: Could not find directory " << lanternDirectoryName << std::endl;
        return;
    }

    // get lantern tree
    TTree* lanternTree = (TTree*)lanternDir->Get(lanternTreeName);
    if (!lanternTree){
        std::cerr << "Error: Could not find TTree " << lanternTreeName << std::endl;
        return;
    }

    //get wirecell directory
    TDirectory* wirecellDir = (TDirectory*)inputFile->Get(wirecellDirectoryName);
    if (!wirecellDir){
        std::cerr << "Error: Could not find directory " << wirecellDirectoryName << std::endl;
        return;
    }

    TTree* wirecellTree1 = (TTree*)wirecellDir->Get(wirecellTreeName1);
    if (!wirecellTree1){
        std::cerr << "Error: Could not find TTree " << wirecellTreeName1 << std::endl;
        return;
    }

    TTree* wirecellTree2 = (TTree*)wirecellDir->Get(wirecellTreeName2);
    if (!wirecellTree2){
        std::cerr << "Error: Could not find TTree " << wirecellTreeName2 << std::endl;
        return;
    }

    TTree* wirecellTree3 = (TTree*)wirecellDir->Get(wirecellTreeName3);
    if (!wirecellTree3){
        std::cerr << "Error: Could not find TTree " << wirecellTreeName3 << std::endl;
        return;
    }

    TTree* wirecellTree4 = (TTree*)wirecellDir->Get(wirecellTreeName4);
    if (!wirecellTree4){
        std::cerr << "Error: Could not find TTree " << wirecellTreeName4 << std::endl;
        return;
    }

    TTree* wirecellTree5 = (TTree*)wirecellDir->Get(wirecellTreeName5);
    if (!wirecellTree5){
        std::cerr << "Error: Could not find TTree " << wirecellTreeName5 << std::endl;
        return;
    }


    // Useful PDG codes
    constexpr int ELECTRON_NEUTRINO = 12;
    constexpr int MUON = 13;
    constexpr int MUON_NEUTRINO = 14;
    constexpr int TAU_NEUTRINO = 16;
    constexpr int PROTON = 2212;
    constexpr int PI_ZERO = 111;
    constexpr int PI_PLUS = 211;
    constexpr int ELECTRON = 11;
    constexpr int PHOTON = 22;

    // Boundaries of the neutrino vertex fiducial volume (cm)
    // This is handled the same way for reco and in MC
    constexpr double FV_X_MIN =   21.5;
    constexpr double FV_X_MAX =  234.85;

    constexpr double FV_Y_MIN = -95.0;  
    constexpr double FV_Y_MAX =  95.0;

    constexpr double FV_Z_MIN =   21.5;
    constexpr double FV_Z_MAX =  966.8;

    // A few helpful dummy constants
    constexpr float BOGUS = 9999.;
    constexpr int BOGUS_INT = 9999;
    constexpr int BOGUS_INDEX = -1;
    constexpr float LOW_FLOAT = -1e30;
    constexpr float DEFAULT_WEIGHT = 1.;

    //mode codes
    constexpr int QE = 0;
    constexpr int RES = 1;
    constexpr int DIS = 2;
    constexpr int COH = 3;
    constexpr int MEC = 10;    

    // Values of parameters to use in analysis cuts
    constexpr float TOPO_SCORE_CUT = 0.3;
    constexpr float COSMIC_IP_CUT = 10.; // cm
    constexpr float CONTAINED_FRAC = 0.7; 
    constexpr float ASSOCIATED_HITS_CUT = 0.5; //fraction of hits associated to track/shower in event
    constexpr float COSMIC_FRAC_CUT = 0.3; //less than this is more likely to be neutrino interaction
    constexpr float VERTEX_SCORE_CUT = 0.8; //greater than this is more likely to be neutrino interaction

    constexpr float DEFAULT_PROTON_PID_CUT = 0.2;
    constexpr float LEAD_P_MIN_MOM_CUT = 0.250; // GeV/c
    constexpr float LEAD_P_MAX_MOM_CUT = 1.; // GeV/c
    constexpr float PROTON_MIN_MOM_CUT = 0.3; //GeV/c
    constexpr float PROTON_MAX_MOM_CUT = 1.0; //GeV/c
    constexpr float PROTON_MIP_CUT = 0.3; //smaller than
    constexpr float PROTON_HIP_CUT = 0.6; //greater than
    constexpr float PROTON_SCORE_CUT = 0.9; //greater than

    constexpr float MUON_P_MIN_MOM_CUT = 0.100; // GeV/c
    constexpr float MUON_P_MAX_MOM_CUT = 1.200; // GeV/c
    constexpr float MUON_MOM_QUALITY_CUT = 0.25; // fractional difference
    constexpr float MUON_TRACK_SCORE_CUT = 0.8;
    constexpr float MUON_VTX_DISTANCE_CUT = 4.; // cm
    constexpr float MUON_LANTERN_VTX_DISTANCE_CUT = 5.; // cm
    constexpr float MUON_LENGTH_CUT = 10.; // cm
    constexpr float MUON_PID_CUT = 0.2;
    constexpr float MUON_MIP_CUT = 0.7; //greater than
    constexpr float MUON_HIP_CUT = 0.2; //smaller than
    constexpr float MUON_E_RANGE_MIN_CUT = 0.04; // GeV
    constexpr float MUON_E_RANGE_MAX_CUT = 4.; // GeV
    constexpr float MUON_E_MCS_MIN_CUT = 4.; // GeV
    constexpr float MUON_UNCONTAINED_LENGTH_CUT = 70.; // cm
    constexpr float MUON_SCORE_CUT = 0.86; //greater than

    constexpr float CHARGED_PI_MOM_CUT = 0.060; // GeV/c
    constexpr float TRACK_SCORE_CUT = 0.5;
    constexpr float CHARGED_PI_MIP_CUT = 0.5; //greater than
    constexpr float CHARGED_PI_HIP_CUT = 0.4; //smaller than
    constexpr float PION_MIN_LENGTH_CUT = 5.; // cm
    constexpr float PION_MAX_LENGTH_CUT = 200.; // cm
    constexpr float CHARGED_PI_SCORE_CUT = 0.64; //greater than

    constexpr float NEUTRAL_PI_MOM_CUT = 0.; // GeV/c
    constexpr float NEUTRAL_PI_SHOWER_SCORE_CUT = 0.2; //less than
    constexpr float NEUTRAL_PI_VTX_ALIGNMENT_CUT = 0.8;
    constexpr float NEUTRAL_PI_CONV_DIST_CUT = 3.; // cm 
    constexpr float NEUTRAL_PI1_CONV_DIST_MAX_CUT = 110.; // cm 
    constexpr float NEUTRAL_PI2_CONV_DIST_MAX_CUT = 120.; // cm 
    constexpr float NEUTRAL_PI_SHR1_ENERGY_CUT = 0.050; // GeV
    constexpr float NEUTRAL_PI_SHR2_ENERGY_CUT = 0.025; // GeV
    constexpr float NEUTRAL_PI_SHR_DEDX_CUT = 1.; // MeV/cm
    constexpr float SHOWER_TRK_LEN_CUT = 250.; // cm
    constexpr float SHOWER_OPEN_ANGLE_CUT = 3.036; // degrees
    constexpr float SHOWER_SUBCLUSTER_CUT = 5.;
    constexpr float SHOWER_PHOTON_SCORE_CUT = 0.82; //greater than
    constexpr float NEUTRAL_PI_INVARM_MIN_CUT = 0.04; // GeV/c^2
    constexpr float NEUTRAL_PI_INVARM_MAX_CUT = 0.27; // GeV/c^2
    constexpr float NEUTRAL_PI_ONESHR_DEDX_CUT = 2.5; // MeV/cm, if only one shower passes selection, apply tighter dedx cut to try to select pi0 showers and reject single photon showers
    constexpr float NEUTRAL_PI_ONESHR_ENERGY_CUT = 0.15; // GeV, if only one shower passes selection, apply energy cut to try to select pi0 showers and reject single photon showers


    // Boundaries of the proton containment volume (used in reco only) in cm
    constexpr double PCV_X_MIN =   10.;
    constexpr double PCV_X_MAX =  246.35;
    constexpr double PCV_Y_MIN = -106.5;
    constexpr double PCV_Y_MAX =  106.5;
    constexpr double PCV_Z_MIN =   10.;
    constexpr double PCV_Z_MAX = 1026.8;

    // Mass values from GENIE v3.0.6
    constexpr double TARGET_MASS = 37.215526; // 40Ar, GeV
    constexpr double NEUTRON_MASS = 0.93956541; // GeV
    constexpr double PROTON_MASS = 0.93827208; // GeV
    constexpr double MUON_MASS = 0.10565837; // GeV
    constexpr double PI_PLUS_MASS = 0.13957000; // GeV
    constexpr double PI_ZERO_MASS = 0.13497680; // GeV


    //declare pointers for branches we will use
    //pandora variables
    Float_t weightSpline;
    Float_t weightTune;

    //truth
    Int_t nu_pdg = 0;
    Int_t ccnc = 0;
    Int_t interaction = 0;
    Float_t nu_e = 0;
    Float_t true_nu_vx = 0;
    Float_t true_nu_vy = 0;
    Float_t true_nu_vz = 0;
    std::vector<Int_t>* true_pdg = nullptr;
    std::vector<Float_t>* true_E = nullptr;
    std::vector<Float_t>* true_endx = nullptr;
    std::vector<Float_t>* true_endy = nullptr;
    std::vector<Float_t>* true_endz = nullptr;
    std::vector<Float_t>* true_px = nullptr;
    std::vector<Float_t>* true_py = nullptr;
    std::vector<Float_t>* true_pz = nullptr;

    //reco neutrino/general
    Int_t nslice = 0;
    Int_t slpdg = 0;
    Int_t npfps = 0;
    Int_t ntracks = 0;
    Int_t nshowers = 0;
    std::vector<Int_t>* reco_pdg = nullptr;
    Float_t topological_score = 0;
    Float_t cosmic_impact_parameter = 0;
    Float_t reco_nu_vx = 0;
    Float_t reco_nu_vy = 0;
    Float_t reco_nu_vz = 0;
    std::vector<Int_t>* generation = nullptr;
    std::vector<Int_t>* planehits_U = nullptr;
    std::vector<Int_t>* planehits_V = nullptr;
    std::vector<Int_t>* planehits_Y = nullptr;
    std::vector<Float_t>* cosmic_topological_score = nullptr;
    std::vector<Int_t>* backtracked_pdg = nullptr;
    Float_t contained_fraction = 0;

    //reco track
    std::vector<Float_t>* pfng2mipfrac = nullptr;
    std::vector<Float_t>* pfng2hipfrac = nullptr;
    std::vector<Float_t>* trk_dir_x = nullptr;
    std::vector<Float_t>* trk_dir_y = nullptr;
    std::vector<Float_t>* trk_dir_z = nullptr;
    std::vector<Float_t>* trk_start_x = nullptr;
    std::vector<Float_t>* trk_start_y = nullptr;
    std::vector<Float_t>* trk_start_z = nullptr;
    std::vector<Float_t>* trk_end_x = nullptr;
    std::vector<Float_t>* trk_end_y = nullptr;
    std::vector<Float_t>* trk_end_z = nullptr;
    std::vector<Float_t>* trk_len = nullptr;
    std::vector<Float_t>* trk_distance = nullptr;
    std::vector<Float_t>* trk_llr_pid = nullptr;
    std::vector<Float_t>* trk_energy_p = nullptr;
    std::vector<Float_t>* trk_energy_mu = nullptr;
    std::vector<Float_t>* trk_range_mom_mu = nullptr;
    std::vector<Float_t>* trk_mcs_mom_mu = nullptr;
    std::vector<Float_t>* trk_score = nullptr;

    //reco leading/subleading shower
    Float_t shr1_energy_cali = 0;
    Float_t shr2_energy_cali = 0;
    Float_t shr1_openangle = 0;
    Float_t shr1_start_x = 0;
    Float_t shr1_start_y = 0;
    Float_t shr1_start_z = 0;
    Float_t shr1_dedx_Y_cali = 0; //using 1x4cm box method
    Float_t shr1_dedx_V_cali = 0;
    Float_t shr1_dedx_U_cali = 0;
    Float_t shr1_llrpid_dedx_Y = 0;
    Float_t shr1_llrpid_dedx_V = 0;
    Float_t shr1_llrpid_dedx_U = 0;
    Float_t shr1_llrpid_dedx = 0;
    Float_t shr1_score = 0;
    Float_t shr1_distance = 0;
    Float_t shr1_tkdistance = 0;

    //reco showers (general)
    std::vector<Float_t>* shr_dedx_u = nullptr;
    std::vector<Float_t>* shr_dedx_v = nullptr;
    std::vector<Float_t>* shr_dedx_y = nullptr;
    std::vector<Float_t>* shr_energy_u = nullptr;
    std::vector<Float_t>* shr_energy_v = nullptr;
    std::vector<Float_t>* shr_energy_y = nullptr;
    std::vector<Float_t>* shr_start_x = nullptr;
    std::vector<Float_t>* shr_start_y = nullptr;
    std::vector<Float_t>* shr_start_z = nullptr;
    std::vector<Float_t>* shr_distance = nullptr;
    std::vector<Float_t>* shr_openangle = nullptr;
    std::vector<Float_t>* shr_llr_pid = nullptr;
    std::vector<Float_t>* shr_score = nullptr;
    std::vector<Float_t>* shr_frac = nullptr;
    std::vector<Int_t>* nugraph_id = nullptr;

    //lantern variables

    //general reco
    Int_t foundVertex = 0;
    Float_t vtx_score = 0;
    Int_t vtxIsFiducial = 0;
    Int_t vtxContainment = 0;
    Float_t vtxFracHitsOnCosmic = 0;

    //tracks
    static const int kMaxTracks = 200;
    Int_t lantern_ntrk = 0;
    Int_t lantern_trk_secondary[kMaxTracks];
    Float_t lantern_trk_startX[kMaxTracks];
    Float_t lantern_trk_startY[kMaxTracks];
    Float_t lantern_trk_startZ[kMaxTracks];
    Float_t lantern_trk_endX[kMaxTracks];
    Float_t lantern_trk_endY[kMaxTracks];
    Float_t lantern_trk_endZ[kMaxTracks];
    Float_t lantern_trk_dirX[kMaxTracks];
    Float_t lantern_trk_dirY[kMaxTracks];
    Float_t lantern_trk_dirZ[kMaxTracks];
    Float_t lantern_distanceToVtx[kMaxTracks];
    Float_t lantern_trk_pi_score[kMaxTracks];
    Float_t lantern_trk_mu_score[kMaxTracks];
    Float_t lantern_trk_p_score[kMaxTracks];
    Int_t lantern_trk_true_pid[kMaxTracks];
    Float_t lantern_trk_reco_energy[kMaxTracks];

    //showers
    static const int kMaxShowers = 100;
    Int_t lantern_nshr = 0;
    Int_t lantern_shr_secondary[kMaxShowers];
    Float_t lantern_shr_startX[kMaxShowers];
    Float_t lantern_shr_startY[kMaxShowers];
    Float_t lantern_shr_startZ[kMaxShowers];
    Float_t lantern_shr_dirX[kMaxShowers];
    Float_t lantern_shr_dirY[kMaxShowers];
    Float_t lantern_shr_dirZ[kMaxShowers];
    Float_t lantern_shr_phscore[kMaxShowers];
    Float_t lantern_shr_energy[kMaxShowers]; //in MeV
    Int_t lantern_shr_true_pid[kMaxShowers];

    //wirecell variables

    //pot
    TTree* potTree = dynamic_cast<TTree*>(inputFile->Get("wcpselection/T_pot"));
    if (!potTree) {
        std::cerr << "Could not find wcpselection/T_pot" << std::endl;
        return;
    }

    Double_t pot_tor875good = 0.0;
    potTree->SetBranchAddress("pot_tor875good", &pot_tor875good);

    double pot = 0.0;
    for (Long64_t i = 0; i < potTree->GetEntries(); ++i) {
        potTree->GetEntry(i);
        pot += pot_tor875good;
    }

    //gen kinematics; T_Eval
    Bool_t match_found = 0;
    Int_t stm_eventtype = 0;
    Int_t stm_lowenergy = 1;
    Int_t stm_LM = 1;
    Int_t stm_TGM = 1;
    Int_t stm_STM = 1;
    Int_t stm_FullDead = 1;

    //kine vars
    Float_t kine_nu_e = 0;

    //spacepoints

    //pfevals
    Float_t reco_nuvtxX = 0;
    Float_t reco_nuvtxY = 0;
    Float_t reco_nuvtxZ = 0;
    Float_t reco_muonMomentum[4];
    Float_t reco_showerMomentum[4];
    Int_t reco_ntracks = 0;
    Int_t reco_id[kMaxTracks] = {};
    Int_t wc_reco_pdg[kMaxTracks] = {};
    Float_t reco_start[kMaxTracks][4] = {};
    Float_t reco_end[kMaxTracks][4] = {};
    Float_t reco_startMomentum[kMaxTracks][4] = {};
    Float_t reco_endMomentum[kMaxTracks][4] = {};
    Int_t reco_larpid_pdg[kMaxTracks] = {};
    Float_t reco_larpid_e_score[kMaxTracks] = {};
    Float_t reco_larpid_mu_score[kMaxTracks] = {};
    Float_t reco_larpid_p_score[kMaxTracks] = {};
    Float_t reco_larpid_pi_score[kMaxTracks] = {};
    Float_t reco_larpid_ph_score[kMaxTracks] = {};
    Int_t reco_truthMatch_pdg[kMaxTracks] = {};
    


    //set branch addresses
    inputTree->SetBranchAddress("weightSpline", &weightSpline);
    inputTree->SetBranchAddress("weightTune", &weightTune);
    inputTree->SetBranchAddress("nu_pdg", &nu_pdg);
    inputTree->SetBranchAddress("ccnc", &ccnc);
    inputTree->SetBranchAddress("interaction", &interaction);
    inputTree->SetBranchAddress("nu_e", &nu_e);
    inputTree->SetBranchAddress("true_nu_vtx_sce_x", &true_nu_vx);
    inputTree->SetBranchAddress("true_nu_vtx_sce_y", &true_nu_vy);
    inputTree->SetBranchAddress("true_nu_vtx_sce_z", &true_nu_vz);
    inputTree->SetBranchAddress("mc_pdg", &true_pdg);
    inputTree->SetBranchAddress("mc_E", &true_E);
    inputTree->SetBranchAddress("mc_endx", &true_endx);
    inputTree->SetBranchAddress("mc_endy", &true_endy);
    inputTree->SetBranchAddress("mc_endz", &true_endz);
    inputTree->SetBranchAddress("mc_px", &true_px);
    inputTree->SetBranchAddress("mc_py", &true_py);
    inputTree->SetBranchAddress("mc_pz", &true_pz);

    inputTree->SetBranchAddress("nslice", &nslice);
    inputTree->SetBranchAddress("slpdg", &slpdg);
    inputTree->SetBranchAddress("n_pfps", &npfps);
    inputTree->SetBranchAddress("n_tracks", &ntracks);
    inputTree->SetBranchAddress("n_showers", &nshowers);
    inputTree->SetBranchAddress("pfpdg", &reco_pdg);
    inputTree->SetBranchAddress("backtracked_pdg", &backtracked_pdg);
    inputTree->SetBranchAddress("contained_fraction", &contained_fraction);
    inputTree->SetBranchAddress("topological_score", &topological_score);
    inputTree->SetBranchAddress("CosmicIP", &cosmic_impact_parameter);
    inputTree->SetBranchAddress("reco_nu_vtx_sce_x", &reco_nu_vx);
    inputTree->SetBranchAddress("reco_nu_vtx_sce_y", &reco_nu_vy);
    inputTree->SetBranchAddress("reco_nu_vtx_sce_z", &reco_nu_vz);
    inputTree->SetBranchAddress("pfp_generation_v", &generation);
    inputTree->SetBranchAddress("pfnplanehits_U", &planehits_U);
    inputTree->SetBranchAddress("pfnplanehits_V", &planehits_V);
    inputTree->SetBranchAddress("pfnplanehits_Y", &planehits_Y);
    inputTree->SetBranchAddress("cosmic_topological_score_v", &cosmic_topological_score);
    inputTree->SetBranchAddress("pfng2mipfrac", &pfng2mipfrac);
    inputTree->SetBranchAddress("pfng2hipfrac", &pfng2hipfrac);

    inputTree->SetBranchAddress("trk_dir_x_v", &trk_dir_x);
    inputTree->SetBranchAddress("trk_dir_y_v", &trk_dir_y);
    inputTree->SetBranchAddress("trk_dir_z_v", &trk_dir_z);
    inputTree->SetBranchAddress("trk_sce_start_x_v", &trk_start_x);
    inputTree->SetBranchAddress("trk_sce_start_y_v", &trk_start_y);
    inputTree->SetBranchAddress("trk_sce_start_z_v", &trk_start_z);
    inputTree->SetBranchAddress("trk_sce_end_x_v", &trk_end_x);
    inputTree->SetBranchAddress("trk_sce_end_y_v", &trk_end_y);
    inputTree->SetBranchAddress("trk_sce_end_z_v", &trk_end_z);
    inputTree->SetBranchAddress("trk_len_v", &trk_len);
    inputTree->SetBranchAddress("trk_distance_v", &trk_distance);
    inputTree->SetBranchAddress("trk_llr_pid_v", &trk_llr_pid);
    inputTree->SetBranchAddress("trk_energy_proton_v", &trk_energy_p);
    inputTree->SetBranchAddress("trk_energy_muon_v", &trk_energy_mu);
    inputTree->SetBranchAddress("trk_range_muon_mom_v", &trk_range_mom_mu);
    inputTree->SetBranchAddress("trk_mcs_muon_mom_v", &trk_mcs_mom_mu);
    inputTree->SetBranchAddress("trk_score_v", &trk_score);

    inputTree->SetBranchAddress("shr_energy_cali", &shr1_energy_cali);
    inputTree->SetBranchAddress("shr_energy_second_cali", &shr2_energy_cali);
    inputTree->SetBranchAddress("shr_openangle", &shr1_openangle);
    inputTree->SetBranchAddress("shr_start_x", &shr1_start_x);
    inputTree->SetBranchAddress("shr_start_y", &shr1_start_y);
    inputTree->SetBranchAddress("shr_start_z", &shr1_start_z);
    inputTree->SetBranchAddress("shr_dedx_Y_cali", &shr1_dedx_Y_cali);
    inputTree->SetBranchAddress("shr_dedx_V_cali", &shr1_dedx_V_cali);
    inputTree->SetBranchAddress("shr_dedx_U_cali", &shr1_dedx_U_cali);
    inputTree->SetBranchAddress("shr_llrpid_dedx_Y", &shr1_llrpid_dedx_Y);
    inputTree->SetBranchAddress("shr_llrpid_dedx_V", &shr1_llrpid_dedx_V);
    inputTree->SetBranchAddress("shr_llrpid_dedx_U", &shr1_llrpid_dedx_U);
    inputTree->SetBranchAddress("shr_llrpid_dedx", &shr1_llrpid_dedx);
    inputTree->SetBranchAddress("shr_score", &shr1_score);
    inputTree->SetBranchAddress("shr_distance", &shr1_distance);
    inputTree->SetBranchAddress("tksh_distance", &shr1_tkdistance);

    inputTree->SetBranchAddress("shr_dedx_u_v", &shr_dedx_u);
    inputTree->SetBranchAddress("shr_dedx_v_v", &shr_dedx_v);
    inputTree->SetBranchAddress("shr_dedx_y_v", &shr_dedx_y);
    inputTree->SetBranchAddress("shr_energy_u_v", &shr_energy_u);
    inputTree->SetBranchAddress("shr_energy_v_v", &shr_energy_v);
    inputTree->SetBranchAddress("shr_energy_y_v", &shr_energy_y);
    inputTree->SetBranchAddress("shr_start_x_v", &shr_start_x);
    inputTree->SetBranchAddress("shr_start_y_v", &shr_start_y);
    inputTree->SetBranchAddress("shr_start_z_v", &shr_start_z);
    inputTree->SetBranchAddress("shr_dist_v", &shr_distance);
    inputTree->SetBranchAddress("shr_openangle_v", &shr_openangle);
    inputTree->SetBranchAddress("shr_llr_pid_v", &shr_llr_pid);
    inputTree->SetBranchAddress("pfng2shravrg", &shr_score);
    inputTree->SetBranchAddress("pfng2shrfrac", &shr_frac);
    inputTree->SetBranchAddress("pfng2semlabel", &nugraph_id);

    lanternTree->SetBranchAddress("foundVertex", &foundVertex);
    lanternTree->SetBranchAddress("vtxScore", &vtx_score);
    lanternTree->SetBranchAddress("vtxIsFiducial", &vtxIsFiducial);
    lanternTree->SetBranchAddress("vtxContainment", &vtxContainment);
    lanternTree->SetBranchAddress("vtxFracHitsOnCosmic", &vtxFracHitsOnCosmic);

    lanternTree->SetBranchAddress("nTracks", &lantern_ntrk);
    lanternTree->SetBranchAddress("trackIsSecondary", lantern_trk_secondary);
    lanternTree->SetBranchAddress("trackStartPosX", lantern_trk_startX);
    lanternTree->SetBranchAddress("trackStartPosY", lantern_trk_startY);
    lanternTree->SetBranchAddress("trackStartPosZ", lantern_trk_startZ);
    lanternTree->SetBranchAddress("trackEndPosX", lantern_trk_endX);
    lanternTree->SetBranchAddress("trackEndPosY", lantern_trk_endY);
    lanternTree->SetBranchAddress("trackEndPosZ", lantern_trk_endZ);
    lanternTree->SetBranchAddress("trackStartDirX", lantern_trk_dirX);
    lanternTree->SetBranchAddress("trackStartDirY", lantern_trk_dirY);
    lanternTree->SetBranchAddress("trackStartDirZ", lantern_trk_dirZ);
    lanternTree->SetBranchAddress("trackDistToVtx", lantern_distanceToVtx);
    lanternTree->SetBranchAddress("trackPiScore", lantern_trk_pi_score);
    lanternTree->SetBranchAddress("trackMuScore", lantern_trk_mu_score);
    lanternTree->SetBranchAddress("trackPrScore", lantern_trk_p_score);
    lanternTree->SetBranchAddress("trackTruePID", lantern_trk_true_pid);
    lanternTree->SetBranchAddress("trackRecoE", lantern_trk_reco_energy);

    lanternTree->SetBranchAddress("nShowers", &lantern_nshr);
    lanternTree->SetBranchAddress("showerIsSecondary", lantern_shr_secondary);
    lanternTree->SetBranchAddress("showerStartPosX", lantern_shr_startX);
    lanternTree->SetBranchAddress("showerStartPosY", lantern_shr_startY);
    lanternTree->SetBranchAddress("showerStartPosZ", lantern_shr_startZ);
    lanternTree->SetBranchAddress("showerStartDirX", lantern_shr_dirX);
    lanternTree->SetBranchAddress("showerStartDirY", lantern_shr_dirY);
    lanternTree->SetBranchAddress("showerStartDirZ", lantern_shr_dirZ);
    lanternTree->SetBranchAddress("showerPhScore", lantern_shr_phscore);
    lanternTree->SetBranchAddress("showerRecoE", lantern_shr_energy);
    lanternTree->SetBranchAddress("showerTruePID", lantern_shr_true_pid);

    //T_eval branch addresses
    wirecellTree2->SetBranchAddress("match_found", &match_found);
    wirecellTree2->SetBranchAddress("stm_eventtype", &stm_eventtype);
    wirecellTree2->SetBranchAddress("stm_lowenergy", &stm_lowenergy);
    wirecellTree2->SetBranchAddress("stm_LM", &stm_LM);
    wirecellTree2->SetBranchAddress("stm_TGM", &stm_TGM);
    wirecellTree2->SetBranchAddress("stm_STM", &stm_STM);
    wirecellTree2->SetBranchAddress("stm_FullDead", &stm_FullDead);

    //T_KINEvars
    wirecellTree4->SetBranchAddress("kine_reco_Enu", &kine_nu_e);

    //T_PFevals branch addresses
    wirecellTree1->SetBranchAddress("reco_nuvtxX", &reco_nuvtxX);
    wirecellTree1->SetBranchAddress("reco_nuvtxY", &reco_nuvtxY);
    wirecellTree1->SetBranchAddress("reco_nuvtxZ", &reco_nuvtxZ);
    wirecellTree1->SetBranchAddress("reco_muonMomentum", &reco_muonMomentum);
    wirecellTree1->SetBranchAddress("reco_showerMomentum", &reco_showerMomentum);
    wirecellTree1->SetBranchAddress("reco_Ntrack", &reco_ntracks);
    wirecellTree1->SetBranchAddress("reco_id", &reco_id);
    wirecellTree1->SetBranchAddress("reco_pdg", &wc_reco_pdg);
    wirecellTree1->SetBranchAddress("reco_startXYZT", &reco_start);
    wirecellTree1->SetBranchAddress("reco_endXYZT", &reco_end);
    wirecellTree1->SetBranchAddress("reco_startMomentum", &reco_startMomentum);
    wirecellTree1->SetBranchAddress("reco_endMomentum", &reco_endMomentum);
    wirecellTree1->SetBranchAddress("reco_larpid_pdg", &reco_larpid_pdg);
    wirecellTree1->SetBranchAddress("reco_larpid_pidScore_el", &reco_larpid_e_score);
    wirecellTree1->SetBranchAddress("reco_larpid_pidScore_mu", &reco_larpid_mu_score);
    wirecellTree1->SetBranchAddress("reco_larpid_pidScore_pr", &reco_larpid_p_score);
    wirecellTree1->SetBranchAddress("reco_larpid_pidScore_pi", &reco_larpid_pi_score);
    wirecellTree1->SetBranchAddress("reco_larpid_pidScore_ph", &reco_larpid_ph_score);
    wirecellTree1->SetBranchAddress("reco_truthMatch_pdg", &reco_truthMatch_pdg);

    //create histograms    
    
    TH1F* hPhotonPhScore = new TH1F("hPhotonPhScore", "Photon; Photon Score; Events", 50, 0., 1.);
    TH1F* hPhotondEdx = new TH1F("hPhotondEdx", "Photon; dE/dx (MeV/cm); Events", 50, 0., 10.);
    TH1F* hPhotonWCPhScore = new TH1F("hPhotonWCPhScore", "Photon; WC Photon Score; Events", 50, 0., 1.);
    
    TH1F* hElectronPhScore = new TH1F("hElectronPhScore", "Electron; Photon Score; Events", 50, 0., 1.);
    TH1F* hElectrondEdx = new TH1F("hElectrondEdx", "Electron; dE/dx (MeV/cm); Events", 50, 0., 10.);
    TH1F* hElectronWCPhScore = new TH1F("hElectronWCPhScore", "Electron; WC Photon Score; Events", 50, 0., 1.);

    TH1F* hMuonPiScore = new TH1F("hMuonPiScore", "Muon; Pion Score; Events", 50, 0., 1.);
    TH1F* hMuonMuScore = new TH1F("hMuonMuScore", "Muon; Muon Score; Events", 50, 0., 1.);
    TH1F* hMuonPrScore = new TH1F("hMuonPrScore", "Muon; Proton Score; Events", 50, 0., 1.);
    TH1F* hMuonHipFrac = new TH1F("hMuonHipFrac", "Muon; HIP Fraction; Events", 50, 0., 1.);
    TH1F* hMuonMipFrac = new TH1F("hMuonMipFrac", "Muon; MIP Fraction; Events", 50, 0., 1.);
    TH1F* hMuonWCPiScore = new TH1F("hMuonWCPiScore", "Muon; WC Pion Score; Events", 50, 0., 1.);
    TH1F* hMuonWCMuScore = new TH1F("hMuonWCMuScore", "Muon; WC Muon Score; Events", 50, 0., 1.);
    TH1F* hMuonWCPrScore = new TH1F("hMuonWCPrScore", "Muon; WC Proton Score; Events", 50, 0., 1.);
    TH1F* hMuonWCPiScorePost = new TH1F("hMuonWCPiScorePost", "Muon; WC Pion Score; Events", 50, 0., 1.);
    TH1F* hMuonWCMuScorePost = new TH1F("hMuonWCMuScorePost", "Muon; WC Muon Score; Events", 50, 0., 1.);
    TH1F* hMuonWCPrScorePost = new TH1F("hMuonWCPrScorePost", "Muon; WC Proton Score; Events", 50, 0., 1.);

    TH1F* hProtonPiScore = new TH1F("hProtonPiScore", "Proton; Pion Score; Events", 50, 0., 1.);
    TH1F* hProtonMuScore = new TH1F("hProtonMuScore", "Proton; Muon Score; Events", 50, 0., 1.);
    TH1F* hProtonPrScore = new TH1F("hProtonPrScore", "Proton; Proton Score; Events", 50, 0., 1.);
    TH1F* hProtonHipFrac = new TH1F("hProtonHipFrac", "Proton; HIP Fraction; Events", 50, 0., 1.);
    TH1F* hProtonMipFrac = new TH1F("hProtonMipFrac", "Proton; MIP Fraction; Events", 50, 0., 1.);
    TH1F* hProtonWCPiScore = new TH1F("hProtonWCPiScore", "Proton; WC Pion Score; Events", 50, 0., 1.);
    TH1F* hProtonWCMuScore = new TH1F("hProtonWCMuScore", "Proton; WC Muon Score; Events", 50, 0., 1.);
    TH1F* hProtonWCPrScore = new TH1F("hProtonWCPrScore", "Proton; WC Proton Score; Events", 50, 0., 1.);
    
    TH1F* hCpiPiScore = new TH1F("hCpiPiScore", "Pion; Pion Score; Events", 50, 0., 1.);
    TH1F* hCpiMuScore = new TH1F("hCpiMuScore", "Pion; Muon Score; Events", 50, 0., 1.);
    TH1F* hCpiPrScore = new TH1F("hCpiPrScore", "Pion; Proton Score; Events", 50, 0., 1.);
    TH1F* hCpiHipFrac = new TH1F("hCpiHipFrac", "Pion; HIP Fraction; Events", 50, 0., 1.);
    TH1F* hCpiMipFrac = new TH1F("hCpiMipFrac", "Pion; MIP Fraction; Events", 50, 0., 1.);
    TH1F* hCpiWCPiScore = new TH1F("hCpiWCPiScore", "Pion; WC Pion Score; Events", 50, 0., 1.);
    TH1F* hCpiWCMuScore = new TH1F("hCpiWCMuScore", "Pion; WC Muon Score; Events", 50, 0., 1.);
    TH1F* hCpiWCPrScore = new TH1F("hCpiWCPrScore", "Pion; WC Proton Score; Events", 50, 0., 1.);

    TH1F* hMuTrackScore = new TH1F("hMuTrackScore", "Muon; Track Score; Events", 50, 0., 1.);
    TH1F* hCpiTrackScore = new TH1F("hCpiTrackScore", "Pion; Track Score; Events", 50, 0., 1.);
    TH1F* hPrTrackScore = new TH1F("hPrTrackScore", "Proton; Track Score; Events", 50, 0., 1.);
    TH1F* hPhTrackScore = new TH1F("hPhTrackScore", "Photon; Track Score; Events", 50, 0., 1.);
    TH1F* hElTrackScore = new TH1F("hElTrackScore", "Electron; Track Score; Events", 50, 0., 1.);

    TH1F* hMuTrackScoreNumuCC = new TH1F("hMuTrackScoreNumuCC", "Muon; Track Score; Events", 50, 0., 1.);
    TH1F* hCpiTrackScoreNumuCC = new TH1F("hCpiTrackScoreNumuCC", "Pion; Track Score; Events", 50, 0., 1.);
    TH1F* hPrTrackScoreNumuCC = new TH1F("hPrTrackScoreNumuCC", "Proton; Track Score; Events", 50, 0., 1.);
    TH1F* hPhTrackScoreNumuCC = new TH1F("hPhTrackScoreNumuCC", "Photon; Track Score; Events", 50, 0., 1.);
    TH1F* hElTrackScoreNumuCC = new TH1F("hElTrackScoreNumuCC", "Electron; Track Score; Events", 50, 0., 1.);

    TH1F* hMuShrScore = new TH1F("hMuShrScore", "Muon; Shower Score; Events", 50, 0., 1.);
    TH1F* hCpiShrScore = new TH1F("hCpiShrScore", "Pion; Shower Score; Events", 50, 0., 1.);
    TH1F* hPrShrScore = new TH1F("hPrShrScore", "Proton; Shower Score; Events", 50, 0., 1.);
    TH1F* hPhShrScore = new TH1F("hPhShrScore", "Photon; Shower Score; Events", 50, 0., 1.);
    TH1F* hElShrScore = new TH1F("hElShrScore", "Electron; Shower Score; Events", 50, 0., 1.);

    TH1F* hMuShrFrac = new TH1F("hMuShrFrac", "Muon; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hCpiShrFrac = new TH1F("hCpiShrFrac", "Pion; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hPrShrFrac = new TH1F("hPrShrFrac", "Proton; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hPhShrFrac = new TH1F("hPhShrFrac", "Photon; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hElShrFrac = new TH1F("hElShrFrac", "Electron; Shower Fraction; Events", 50, 0., 1.);

    TH1F* hMuTrackLength = new TH1F("hMuTrackLength", "Muon; Track Length (cm); Events", 50, 0., 500.);
    TH1F* hCpiTrackLength = new TH1F("hCpiTrackLength", "Pion; Track Length (cm); Events", 50, 0., 500.);
    TH1F* hPrTrackLength = new TH1F("hProtonTrackLength", "Proton; Track Length (cm); Events", 50, 0., 500.);

    TH1F* hMuShrScoreNumuCC = new TH1F("hMuShrScoreNumuCC", "Muon; Shower Score; Events", 50, 0., 1.);
    TH1F* hCpiShrScoreNumuCC = new TH1F("hCpiShrScoreNumuCC", "Pion; Shower Score; Events", 50, 0., 1.);
    TH1F* hPrShrScoreNumuCC = new TH1F("hPrShrScoreNumuCC", "Proton; Shower Score; Events", 50, 0., 1.);
    TH1F* hPhShrScoreNumuCC = new TH1F("hPhShrScoreNumuCC", "Photon; Shower Score; Events", 50, 0., 1.);
    TH1F* hElShrScoreNumuCC = new TH1F("hElShrScoreNumuCC", "Electron; Shower Score; Events", 50, 0., 1.);

    TH1F* hMuShrFracNumuCC = new TH1F("hMuShrFracNumuCC", "Muon; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hCpiShrFracNumuCC = new TH1F("hCpiShrFracNumuCC", "Pion; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hPrShrFracNumuCC = new TH1F("hPrShrFracNumuCC", "Proton; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hPhShrFracNumuCC = new TH1F("hPhShrFracNumuCC", "Photon; Shower Fraction; Events", 50, 0., 1.);
    TH1F* hElShrFracNumuCC = new TH1F("hElShrFracNumuCC", "Electron; Shower Fraction; Events", 50, 0., 1.);

    TH1F* hMuNGID = new TH1F("hMuNGID", "Muon; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hCpiNGID = new TH1F("hCpiNGID", "Pion; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hPrNGID = new TH1F("hPrNGID", "Proton; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hPhNGID = new TH1F("hPhNGID", "Photon; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hElNGID = new TH1F("hElNGID", "Electron; Neutrino Graph ID; Events", 5, 0, 4);

    TH1F* hMuNGIDNumuCC = new TH1F("hMuNGIDNumuCC", "Muon; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hCpiNGIDNumuCC = new TH1F("hCpiNGIDNumuCC", "Pion; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hPrNGIDNumuCC = new TH1F("hPrNGIDNumuCC", "Proton; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hPhNGIDNumuCC = new TH1F("hPhNGIDNumuCC", "Photon; Neutrino Graph ID; Events", 5, 0, 4);
    TH1F* hElNGIDNumuCC = new TH1F("hElNGIDNumuCC", "Electron; Neutrino Graph ID; Events", 5, 0, 4);

    //loop over events
    Long64_t nEntries = inputTree->GetEntries();
    std::cout << "Total number of entries: " << nEntries << std::endl;
    for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry) {

        inputTree->GetEntry(iEntry);
        lanternTree->GetEntry(iEntry);
        wirecellTree1->GetEntry(iEntry);
        wirecellTree2->GetEntry(iEntry);
        wirecellTree4->GetEntry(iEntry);

        Float_t weight = weightSpline * weightTune;
        if (!(std::isfinite(weight) && weight >= 0. && weight <= 30.)) weight = 1.0; //check for unphysical weight values and set to 1 if found

        //pandora preselection
        bool in_fv_reco_pand = (reco_nu_vx > FV_X_MIN && reco_nu_vx < FV_X_MAX &&
                            reco_nu_vy > FV_Y_MIN && reco_nu_vy < FV_Y_MAX &&
                            reco_nu_vz > FV_Z_MIN && reco_nu_vz < FV_Z_MAX);
        
        
        // Identify muon
        Int_t muon_candidate_idx_pand = BOGUS_INDEX;

        size_t nReconstructedParticles = npfps;

        //muon candidate selection based on pandora
        std::vector<int> muon_candidate_indices;
        std::vector<float> muon_lengths;

        for (size_t i = 0; i < nReconstructedParticles; ++i){
            Int_t gen = generation->at(i);
            Int_t true_pdg = std::abs(backtracked_pdg->at(i));
            Float_t trk_score_val = trk_score->at(i);
            Float_t mip_frac = pfng2mipfrac->at(i);
            Float_t hip_frac = pfng2hipfrac->at(i);
            Float_t planehits_u = planehits_U->at(i);
            Float_t planehits_v = planehits_V->at(i);
            Float_t planehits_y = planehits_Y->at(i);
            Float_t trkLen = trk_len->at(i);
            Float_t trkMomMuMCS = trk_mcs_mom_mu->at(i);
            Float_t trkMomMuRange = trk_range_mom_mu->at(i);
            Float_t trkEndx = trk_end_x->at(i);
            Float_t trkEndy = trk_end_y->at(i);
            Float_t trkEndz = trk_end_z->at(i);

            if (planehits_u <= 0 || planehits_v <= 0 || planehits_y <= 0) continue; //skip unphysical values or not well reconstructed particles

            if (gen == 2 && trk_score_val > MUON_TRACK_SCORE_CUT && mip_frac > MUON_MIP_CUT && hip_frac < MUON_HIP_CUT){
                float E_mcs = std::sqrt(trkMomMuMCS*trkMomMuMCS + MUON_MASS*MUON_MASS);
                float E_range = std::sqrt(trkMomMuRange*trkMomMuRange + MUON_MASS*MUON_MASS);
                //if contained, use range energy; if not, use MCS energy and apply cut to help separate from misreconstructed tracks
                if (trkEndx > FV_X_MIN && trkEndx < FV_X_MAX && trkEndy > FV_Y_MIN && trkEndy < FV_Y_MAX && trkEndz > FV_Z_MIN && trkEndz < FV_Z_MAX){
                    if (E_range >= MUON_E_RANGE_MIN_CUT && E_range <= MUON_E_RANGE_MAX_CUT) {
                        //pass energy cuts
                        muon_candidate_indices.push_back(i);
                        muon_lengths.push_back(trkLen);

                    }
                    else continue; //fail energy cuts
                }
                else {
                    if (E_mcs >= MUON_E_MCS_MIN_CUT && trkLen > MUON_UNCONTAINED_LENGTH_CUT) {
                        //pass energy cut
                        muon_candidate_indices.push_back(i);
                        muon_lengths.push_back(trkLen);
                    }
                    else continue; //fail energy cut
                }
                
            }
        }

        //choose muon candidate with longest track length if multiple muon candidates, to help separate from misreconstructed tracks
        if (muon_candidate_indices.size() > 1){
            int longest_idx = 0;
            int longest_length = 0;
            for (size_t i = 0; i < muon_candidate_indices.size(); ++i){
                if (muon_lengths[i] > longest_length){
                    longest_length = muon_lengths[i];
                    longest_idx = i;
                }
            }
            muon_candidate_idx_pand = muon_candidate_indices[longest_idx];
        }
        else if (muon_candidate_indices.size() == 1){
            muon_candidate_idx_pand = muon_candidate_indices[0];
        }

        bool presel_pand = (nslice == 1 && topological_score > TOPO_SCORE_CUT && cosmic_impact_parameter > COSMIC_IP_CUT && in_fv_reco_pand && contained_fraction > CONTAINED_FRAC && muon_candidate_idx_pand != BOGUS_INDEX);


        //lantern preselection
        // Identify muon and pion candidates
        Int_t muon_candidate_idx_lant = BOGUS_INDEX;
        Int_t pion_candidate_idx_lant = BOGUS_INDEX;
        Int_t lead_shower_idx_lant = BOGUS_INDEX;
        Int_t sublead_shower_idx_lant = BOGUS_INDEX;
        Int_t n_cpions_lant = 0;
        Int_t n_npions_lant = 0;
        Int_t n_muons_lant = 0;

        //muon selection based on lantern
        std::vector<int> muon_candidate_indices_lant;
        std::vector<float> muon_scores_lant;

        size_t nTracks = lantern_ntrk;
        for (size_t j = 0; j < nTracks; ++j){
            bool isSecondary = lantern_trk_secondary[j];
            Float_t pi_score = exp(lantern_trk_pi_score[j]); //convert from log score to regular score for better interpretability
            Float_t mu_score = exp(lantern_trk_mu_score[j]); //convert from log score to regular score for better interpretability
            Float_t p_score = exp(lantern_trk_p_score[j]); //convert from log score to regular score for better interpretability
            Float_t reco_energy = lantern_trk_reco_energy[j];
            Float_t trkStartX = lantern_trk_startX[j];
            Float_t trkStartY = lantern_trk_startY[j];
            Float_t trkStartZ = lantern_trk_startZ[j];
            Float_t trkEndX = lantern_trk_endX[j];
            Float_t trkEndY = lantern_trk_endY[j];
            Float_t trkEndZ = lantern_trk_endZ[j];
            Float_t trkDistToVtx = lantern_distanceToVtx[j];

            Float_t true_pdg = std::abs(lantern_trk_true_pid[j]);

            Float_t trkLen = std::sqrt(std::pow(trkEndX - trkStartX, 2) + std::pow(trkEndY - trkStartY, 2) + std::pow(trkEndZ - trkStartZ, 2));
            Float_t muMom = std::sqrt(reco_energy*reco_energy - MUON_MASS*MUON_MASS); //use muon mass to calculate momentum

            if (!isSecondary && trkDistToVtx < MUON_LANTERN_VTX_DISTANCE_CUT) {
                if(mu_score > MUON_SCORE_CUT && trkLen > MUON_LENGTH_CUT && muMom > MUON_P_MIN_MOM_CUT){
                    muon_candidate_indices_lant.push_back(j);
                    muon_scores_lant.push_back(mu_score);
                }
            }
        }

        if (muon_candidate_indices_lant.size() > 1){
            int highest_score_idx = 0;
            float highest_score = -999.;
            for (size_t i = 0; i < muon_candidate_indices_lant.size(); ++i){
                if (muon_scores_lant[i] > highest_score){
                    highest_score = muon_scores_lant[i];
                    highest_score_idx = i;
                }
            }
            muon_candidate_idx_lant = muon_candidate_indices_lant[highest_score_idx];
        }
        else if (muon_candidate_indices_lant.size() == 1){
            muon_candidate_idx_lant = muon_candidate_indices_lant[0];
        }

        //preselection
        bool presel_lant = (foundVertex==1 && vtx_score > VERTEX_SCORE_CUT && vtxIsFiducial==1 && vtxContainment==1 && vtxFracHitsOnCosmic < COSMIC_FRAC_CUT && muon_candidate_idx_lant != BOGUS_INDEX);

        
        //fill histograms for muon, proton, and charged pion MIP and HIP fractions#
        for (size_t i = 0; i < nReconstructedParticles; ++i){
            if (!presel_pand) continue; //only look at MIP/HIP fractions for particles in events that pass preselection to focus on well reconstructed events and reduce background from misreconstructed particles
            Int_t pdg = std::abs(backtracked_pdg->at(i));
            Float_t mip_frac = pfng2mipfrac->at(i);
            Float_t hip_frac = pfng2hipfrac->at(i);
            Float_t dEdx = shr_dedx_y->at(i);
            Float_t track_score = trk_score->at(i);
            Float_t shr_score_val = shr_score->at(i);
            Float_t shr_frac_val = shr_frac->at(i);
            Float_t trkLen = trk_len->at(i);
            Int_t ng_id = nugraph_id->at(i);
            float energy = 0;
                    if (shr_energy_u->at(i) > 0){
                        energy += shr_energy_u->at(i)*0.001; //convert from MeV to GeV
                    }
                    if (shr_energy_v->at(i) > 0){
                        energy += shr_energy_v->at(i)*0.001; //convert from MeV to GeV
                    }
                    if (shr_energy_y->at(i) > 0){
                        energy += shr_energy_y->at(i)*0.001; //convert from MeV to GeV
                    }

            int gen = generation->at(i);
            
            if (gen != 2) continue; //only look at particles directly from neutrino interaction to reduce background from secondary particles and misreconstructed particles
            if (pdg == MUON){
                if (mip_frac >= 0. && mip_frac <= 1.) hMuonMipFrac->Fill(mip_frac, weight);
                if (hip_frac >= 0. && hip_frac <= 1.) hMuonHipFrac->Fill(hip_frac, weight);
                if (track_score >= 0. && track_score <= 1.&& energy >= 0.5) hMuTrackScore->Fill(track_score, weight);
                if (shr_score_val >= 0. && shr_score_val <= 1. && energy >= 0.5) hMuShrScore->Fill(shr_score_val, weight);
                if (shr_frac_val >= 0. && shr_frac_val <= 1. && energy >= 0.5) hMuShrFrac->Fill(shr_frac_val, weight);
                if (trkLen > 0.) hMuTrackLength->Fill(trkLen, weight);
                if (energy >= 0.5) hMuNGID->Fill(ng_id, weight);
                break;
            }
            else if (pdg == PROTON){
                if (mip_frac >= 0. && mip_frac <= 1.) hProtonMipFrac->Fill(mip_frac, weight);
                if (hip_frac >= 0. && hip_frac <= 1.) hProtonHipFrac->Fill(hip_frac, weight);
                if (track_score >= 0. && track_score <= 1.&& energy >= 0.5) hPrTrackScore->Fill(track_score, weight);
                if (shr_score_val >= 0. && shr_score_val <= 1.&& energy >= 0.5) hPrShrScore->Fill(shr_score_val, weight);
                if (shr_frac_val >= 0. && shr_frac_val <= 1. && energy >= 0.5) hPrShrFrac->Fill(shr_frac_val, weight);
                if (trkLen > 0.) hPrTrackLength->Fill(trkLen, weight);
                if (energy >= 0.5) hPrNGID->Fill(ng_id, weight);
                break;
            }
            else if (pdg == PI_PLUS){
                if (mip_frac >= 0. && mip_frac <= 1.) hCpiMipFrac->Fill(mip_frac, weight);
                if (hip_frac >= 0. && hip_frac <= 1.) hCpiHipFrac->Fill(hip_frac, weight);
                if (track_score >= 0. && track_score <= 1.&& energy >= 0.5) hCpiTrackScore->Fill(track_score, weight);
                if (shr_score_val >= 0. && shr_score_val <= 1.&& energy >= 0.5) hCpiShrScore->Fill(shr_score_val, weight);
                if (shr_frac_val >= 0. && shr_frac_val <= 1. && energy >= 0.5) hCpiShrFrac->Fill(shr_frac_val, weight);
                if (trkLen > 0.) hCpiTrackLength->Fill(trkLen, weight);
                if (energy >= 0.5) hCpiNGID->Fill(ng_id, weight);
                break;
            }
            if (pdg == PHOTON){
                if (dEdx > 0.) hPhotondEdx->Fill(dEdx);
                if (track_score >= 0. && track_score <= 1.&& energy >= 0.55) hPhTrackScore->Fill(track_score, weight);
                if (shr_score_val >= 0. && shr_score_val <= 1.&& energy >= 0.5) hPhShrScore->Fill(shr_score_val, weight);
                if (shr_frac_val >= 0. && shr_frac_val <= 1. && energy >= 0.5) hPhShrFrac->Fill(shr_frac_val, weight);
                if (energy >= 0.5) hPhNGID->Fill(ng_id, weight);
                break;
            }
            else if (pdg == ELECTRON){
                if (dEdx > 0.) hElectrondEdx->Fill(dEdx);
                if (track_score >= 0. && track_score <= 1.&& energy >= 0.5) hElTrackScore->Fill(track_score, weight);
                if (shr_score_val >= 0. && shr_score_val <= 1.&& energy >= 0.5) hElShrScore->Fill(shr_score_val, weight);
                if (shr_frac_val >= 0. && shr_frac_val <= 1. && energy >= 0.5) hElShrFrac->Fill(shr_frac_val, weight);
                if (energy >= 0.5) hElNGID->Fill(ng_id, weight);
                break;
            }
        }
                

        //fill histograms for photon shower photon score
        size_t nShowers = lantern_nshr;
        if (nShowers > 0){
            for (size_t j = 0; j < nShowers; ++j){
                if(!presel_lant) continue; //only look at shower scores for showers in events that pass preselection to focus on well reconstructed events and reduce background from misreconstructed showers
                Float_t Orgphscore = lantern_shr_phscore[j];
                if (Orgphscore == -99.) continue; //skip unphysical values
                Float_t phscore = exp(Orgphscore); //convert from log score to regular score for better interpretability
                Int_t true_pid = std::abs(lantern_shr_true_pid[j]);
                if (std::isinf(phscore) || std::isnan(phscore)) continue; //skip NaN values
                if (phscore < 0. || phscore > 1.) continue; //skip values outside of valid range
                if (true_pid == PHOTON){
                    hPhotonPhScore->Fill(phscore, weight);
                    break;
                }
                else if (true_pid == ELECTRON){
                    hElectronPhScore->Fill(phscore, weight);
                    break;
                }

            }
        }

        //fill histograms for muon, proton, and charged pion track pion/muon/proton scores
        if (nTracks > 0){
            for (size_t j = 0; j < nTracks; ++j){
                if (!presel_lant) continue; //only look at track scores for tracks in events that pass preselection to focus on well reconstructed events and reduce background from misreconstructed tracks
                Float_t pi_score = exp(lantern_trk_pi_score[j]); //convert from log score to regular score for better interpretability
                Float_t mu_score = exp(lantern_trk_mu_score[j]);
                Float_t pr_score = exp(lantern_trk_p_score[j]);
                Int_t true_pid = std::abs(lantern_trk_true_pid[j]);
                //if (pi_score == -99. || mu_score == -99. || pr_score == -99.) continue; //skip unphysical values
                //if (std::isinf(pi_score) || std::isnan(pi_score) || std::isinf(mu_score) || std::isnan(mu_score) || std::isinf(pr_score) || std::isnan(pr_score)) continue; //skip NaN values
                if (true_pid == MUON){
                    if (pi_score >= 0. && pi_score <= 1.) hMuonPiScore->Fill(pi_score, weight);
                    if (mu_score >= 0. && mu_score <= 1.) hMuonMuScore->Fill(mu_score, weight);
                    if (pr_score >= 0. && pr_score <= 1.) hMuonPrScore->Fill(pr_score, weight);
                    break;
                }
                else if (true_pid == PROTON){
                    if (pi_score >= 0. && pi_score <= 1.) hProtonPiScore->Fill(pi_score, weight);
                    if (mu_score >= 0. && mu_score <= 1.) hProtonMuScore->Fill(mu_score, weight);
                    if (pr_score >= 0. && pr_score <= 1.) hProtonPrScore->Fill(pr_score, weight);
                    break;
                }
                else if (true_pid == PI_PLUS){
                    if (pi_score >= 0. && pi_score <= 1.) hCpiPiScore->Fill(pi_score, weight);
                    if (mu_score >= 0. && mu_score <= 1.) hCpiMuScore->Fill(mu_score, weight);
                    if (pr_score >= 0. && pr_score <= 1.) hCpiPrScore->Fill(pr_score, weight);
                    break;
                }
            }
        }

        if(nu_pdg == 14 && ccnc == 0){ //if numu CC, fill track score histograms for tracks in these events to see how well track score separates tracks in numu CC events from other types of events
            for (size_t j = 0; j < nReconstructedParticles; ++j){
                Float_t track_score = trk_score->at(j);
                Int_t true_pid = std::abs(backtracked_pdg->at(j));
                Float_t shr_score_val = shr_score->at(j);
                Float_t shr_frac_val = shr_frac->at(j);
                float energy = 0;
                if (shr_energy_u->at(j) > 0){
                    energy += shr_energy_u->at(j)*0.001; //convert from MeV to GeV
                }
                if (shr_energy_v->at(j) > 0){
                    energy += shr_energy_v->at(j)*0.001; //convert from MeV to GeV
                }
                if (shr_energy_y->at(j) > 0){         
                   energy += shr_energy_y->at(j)*0.001; //convert from MeV to GeV
                }
                if (energy < 0.5) continue; //only look at tracks with associated shower energy > 250 MeV to focus on well reconstructed tracks and reduce background from misreconstructed tracks

                if (track_score >= 0. && track_score <= 1.){
                    if (true_pid == MUON) hMuTrackScoreNumuCC->Fill(track_score, weight);
                    else if (true_pid == PROTON) hPrTrackScoreNumuCC->Fill(track_score, weight);
                    else if (true_pid == PI_PLUS) hCpiTrackScoreNumuCC->Fill(track_score, weight);
                    else if (true_pid == PHOTON) hPhTrackScoreNumuCC->Fill(track_score, weight);
                    else if (true_pid == ELECTRON) hElTrackScoreNumuCC->Fill(track_score, weight);
                }
                if(shr_score_val >= 0. && shr_score_val <= 1.){
                    if (true_pid == MUON) hMuShrScoreNumuCC->Fill(shr_score_val, weight);
                    else if (true_pid == PROTON) hPrShrScoreNumuCC->Fill(shr_score_val, weight);
                    else if (true_pid == PI_PLUS) hCpiShrScoreNumuCC->Fill(shr_score_val, weight);
                    else if (true_pid == PHOTON) hPhShrScoreNumuCC->Fill(shr_score_val, weight);
                    else if (true_pid == ELECTRON) hElShrScoreNumuCC->Fill(shr_score_val, weight);
                }
                if(shr_frac_val >= 0. && shr_frac_val <= 1.){
                    if (true_pid == MUON) hMuShrFracNumuCC->Fill(shr_frac_val, weight);
                    else if (true_pid == PROTON) hPrShrFracNumuCC->Fill(shr_frac_val, weight);
                    else if (true_pid == PI_PLUS) hCpiShrFracNumuCC->Fill(shr_frac_val, weight);
                    else if (true_pid == PHOTON) hPhShrFracNumuCC->Fill(shr_frac_val, weight);
                    else if (true_pid == ELECTRON) hElShrFracNumuCC->Fill(shr_frac_val, weight);
                }
                if (true_pid == MUON) hMuNGIDNumuCC->Fill(nugraph_id->at(j), weight);
                else if (true_pid == PROTON) hPrNGIDNumuCC->Fill(nugraph_id->at(j), weight);
                else if (true_pid == PI_PLUS) hCpiNGIDNumuCC->Fill(nugraph_id->at(j), weight);
                else if (true_pid == PHOTON) hPhNGIDNumuCC->Fill(nugraph_id->at(j), weight);
                else if (true_pid == ELECTRON) hElNGIDNumuCC->Fill(nugraph_id->at(j), weight);
            }
        }

        //wirecell selection
        bool presel_wc = false;

        Int_t muon_candidate_idx_wc = BOGUS_INDEX;
        Int_t pion_candidate_idx_wc = BOGUS_INDEX;
        Int_t lead_shower_idx_wc = BOGUS_INDEX;
        Int_t sublead_shower_idx_wc = BOGUS_INDEX;
        Int_t shower_idx_wc = BOGUS_INDEX;
        float E_shr1_wc = 0;
        Int_t n_cpions_wc = 0;
        Int_t n_npions_wc = 0;
        Int_t n_muons_wc = 0;
        Int_t n_showers_wc = 0;
        Int_t n_mips_wc = 0;
        Int_t n_cont_wc = 0;

        //muon selection based on wirecell
        std::vector<int> muon_candidate_indices_wc;
        std::vector<float> muon_scores_wc;


        bool in_fv_wc = (reco_nuvtxX > FV_X_MIN && reco_nuvtxX < FV_X_MAX &&
                         reco_nuvtxY > FV_Y_MIN && reco_nuvtxY < FV_Y_MAX &&
                         reco_nuvtxZ > FV_Z_MIN && reco_nuvtxZ < FV_Z_MAX);

        bool gen_nu = (match_found == 1 && stm_eventtype != 0 && stm_lowenergy == 0 && stm_LM == 0 && stm_TGM == 0 && stm_STM == 0 && stm_FullDead == 0 && kine_nu_e > 0);

        size_t n_particles_wc = reco_ntracks;

        for (size_t j = 0; j < n_particles_wc; ++j){
            int pdg = std::abs(wc_reco_pdg[j]);
            int id = reco_id[j];
            Float_t* start = reco_start[j];
            Float_t* end = reco_end[j];
            Float_t larpid_mu = std::exp(reco_larpid_mu_score[j]); //convert from log scale to linear scale for better interpretability, since the cut value is easier to understand in linear scale
            Float_t larpid_pi = std::exp(reco_larpid_pi_score[j]);
            Float_t larpid_p = std::exp(reco_larpid_p_score[j]);
            Float_t* start_mom = reco_startMomentum[j];
            Float_t* end_mom = reco_endMomentum[j];
            Float_t true_pdg = std::abs(reco_truthMatch_pdg[j]);

            Float_t distToVtx = std::sqrt(std::pow(start[0] - reco_nuvtxX, 2) + std::pow(start[1] - reco_nuvtxY, 2) + std::pow(start[2] - reco_nuvtxZ, 2));
            Float_t reco_energy = start_mom[3]; //in GeV
            Float_t trk_len = std::sqrt(std::pow(end[0] - start[0], 2) + std::pow(end[1] - start[1], 2) + std::pow(end[2] - start[2], 2));
            bool isContained = (end[0] > FV_X_MIN && end[0] < FV_X_MAX && end[1] > FV_Y_MIN && end[1] < FV_Y_MAX && end[2] > FV_Z_MIN && end[2] < FV_Z_MAX);
            Float_t mom = std::sqrt(end_mom[0]*end_mom[0] + end_mom[1]*end_mom[1] + end_mom[2]*end_mom[2]); //in GeV/c

            if (larpid_mu > MUON_SCORE_CUT || larpid_pi > CHARGED_PI_SCORE_CUT) n_mips_wc++; //count number of mip-like tracks based on score

            if (isContained) n_cont_wc++; //count number of contained particles

            if(in_fv_wc && gen_nu && n_cont_wc >= 1){
                if(true_pdg == MUON){
                    if(larpid_mu >= 0. && larpid_mu <= 1.) hMuonWCMuScore->Fill(larpid_mu, weight);
                    if(larpid_pi >= 0. && larpid_pi <= 1.) hMuonWCPiScore->Fill(larpid_pi, weight);
                    if(larpid_p >= 0. && larpid_p <= 1.) hMuonWCPrScore->Fill(larpid_p, weight);
                }
            }

            if (distToVtx < MUON_LANTERN_VTX_DISTANCE_CUT && larpid_mu > MUON_SCORE_CUT && trk_len > MUON_LENGTH_CUT && reco_energy > MUON_E_RANGE_MIN_CUT) {
                if (isContained && reco_energy > MUON_E_RANGE_MAX_CUT) continue; //apply energy cut for contained tracks to help separate from misreconstructed tracks
                if (!isContained && trk_len < MUON_UNCONTAINED_LENGTH_CUT) continue; //apply length cut for uncontained tracks to help separate from misreconstructed tracks
                if (!isContained && reco_energy < MUON_E_MCS_MIN_CUT) continue; //apply energy cut for uncontained tracks to help separate from misreconstructed tracks
                muon_candidate_indices_wc.push_back(j);
                muon_scores_wc.push_back(larpid_mu);
                n_muons_wc++;
                
            }

        }

        if (muon_candidate_indices_wc.size() > 1){
            int highest_score_idx = 0;
            float highest_score = -999.;
            for (size_t i = 0; i < muon_candidate_indices_wc.size(); ++i){
                if (muon_scores_wc[i] > highest_score){
                    highest_score = muon_scores_wc[i];
                    highest_score_idx = i;
                }
            }
            muon_candidate_idx_wc = muon_candidate_indices_wc[highest_score_idx];
        }
        else if (muon_candidate_indices_wc.size() == 1){
            muon_candidate_idx_wc = muon_candidate_indices_wc[0];
        }

        presel_wc = (in_fv_wc && muon_candidate_idx_wc != BOGUS_INDEX && gen_nu && n_cont_wc >= 1); 
       
        //pion candidate selection if passes preselection
        if (presel_wc){
            for (size_t j = 0; j < n_particles_wc; ++j){
                int pdg = std::abs(wc_reco_pdg[j]);
                int id = reco_id[j];
                Float_t* start = reco_start[j];
                Float_t* end = reco_end[j];
                Float_t larpid_mu = std::exp(reco_larpid_mu_score[j]); //convert from log scale to linear scale for better interpretability, since the cut value is easier to understand in linear scale
                Float_t larpid_pi = std::exp(reco_larpid_pi_score[j]);
                Float_t larpid_p = std::exp(reco_larpid_p_score[j]);
                Float_t larpid_ph = std::exp(reco_larpid_ph_score[j]);
                Float_t* start_mom = reco_startMomentum[j];
                Float_t* end_mom = reco_endMomentum[j];
                Float_t true_pdg = std::abs(reco_truthMatch_pdg[j]);

                Float_t distToVtx = std::sqrt(std::pow(start[0] - reco_nuvtxX, 2) + std::pow(start[1] - reco_nuvtxY, 2) + std::pow(start[2] - reco_nuvtxZ, 2));
                Float_t reco_energy = start_mom[3]; //in GeV
                Float_t trk_len = std::sqrt(std::pow(end[0] - start[0], 2) + std::pow(end[1] - start[1], 2) + std::pow(end[2] - start[2], 2));
                bool isContained = (end[0] > FV_X_MIN && end[0] < FV_X_MAX && end[1] > FV_Y_MIN && end[1] < FV_Y_MAX && end[2] > FV_Z_MIN && end[2] < FV_Z_MAX);
                Float_t mom = std::sqrt(end_mom[0]*end_mom[0] + end_mom[1]*end_mom[1] + end_mom[2]*end_mom[2]); //in GeV/c

                if(true_pdg == PI_PLUS){
                    if (larpid_pi >= 0. && larpid_pi <= 1.) hCpiWCPiScore->Fill(larpid_pi, weight);
                    if (larpid_mu >= 0. && larpid_mu <= 1.) hCpiWCMuScore->Fill(larpid_mu, weight);
                    if (larpid_p >= 0. && larpid_p <= 1.) hCpiWCPrScore->Fill(larpid_p, weight);
                }
                if(true_pdg == PROTON){
                    if (larpid_pi >= 0. && larpid_pi <= 1.) hProtonWCPiScore->Fill(larpid_pi, weight);
                    if (larpid_mu >= 0. && larpid_mu <= 1.) hProtonWCMuScore->Fill(larpid_mu, weight);
                    if (larpid_p >= 0. && larpid_p <= 1.) hProtonWCPrScore->Fill(larpid_p, weight);
                }
                if(true_pdg == MUON){
                    if (larpid_pi >= 0. && larpid_pi <= 1.) hMuonWCPiScorePost->Fill(larpid_pi, weight);
                    if (larpid_mu >= 0. && larpid_mu <= 1.) hMuonWCMuScorePost->Fill(larpid_mu, weight);
                    if (larpid_p >= 0. && larpid_p <= 1.) hMuonWCPrScorePost->Fill(larpid_p, weight);
                }
                if(true_pdg == PHOTON){
                    if (larpid_ph >= 0. && larpid_ph <= 1.) hPhotonWCPhScore->Fill(larpid_ph, weight);
                }
                if(true_pdg == ELECTRON){
                    if (larpid_ph >= 0. && larpid_ph <= 1.) hElectronWCPhScore->Fill(larpid_ph, weight);
                }
            }
        
        }
        
    }

    //draw histograms
    
    draw_track_histogram(hMuonMipFrac, hProtonMipFrac, hCpiMipFrac, "MIP Fraction for Muon, Proton, and Charged Pion", "MIP Fraction", "outputs/MipFractionComparison.png");
    draw_track_histogram(hMuonHipFrac, hProtonHipFrac, hCpiHipFrac, "HIP Fraction for Muon, Proton, and Charged Pion", "HIP Fraction", "outputs/HipFractionComparison.png");
    
    draw_shower_histogram(hPhotonPhScore, hElectronPhScore, "Photon Score for Photon and Electron Showers", "Photon Score", "outputs/PhotonScoreComparison.png");
    draw_shower_histogram(hPhotondEdx, hElectrondEdx, "dE/dx for Photon and Electron Showers", "dE/dx (MeV/cm)", "outputs/ShowerdEdxComparison.png");
    draw_shower_histogram(hPhotonWCPhScore, hElectronWCPhScore, "Photon Score for Photon and Electron Showers (Wirecell)", "Photon Score", "outputs/WCPhotonScoreComparison.png");
    
    draw_track_histogram(hMuonPiScore, hProtonPiScore, hCpiPiScore, "Pion Score for Muon, Proton, and Charged Pion Tracks", "Pion Score", "outputs/PionScoreComparison.png");
    draw_track_histogram(hMuonMuScore, hProtonMuScore, hCpiMuScore, "Muon Score for Muon, Proton, and Charged Pion Tracks", "Muon Score", "outputs/MuonScoreComparison.png");
    draw_track_histogram(hMuonPrScore, hProtonPrScore, hCpiPrScore, "Proton Score for Muon, Proton, and Charged Pion Tracks", "Proton Score", "outputs/ProtonScoreComparison.png");
    draw_track_histogram(hMuonWCMuScore, hProtonWCMuScore, hCpiWCMuScore, "Muon Score for Muon, Proton, and Charged Pion Tracks (Wirecell)", "Muon Score", "outputs/WCMuonScoreComparison.png");
    draw_track_histogram(hMuonWCPiScore, hProtonWCPiScore, hCpiWCPiScore, "Pion Score for Muon, Proton, and Charged Pion Tracks (Wirecell)", "Pion Score", "outputs/WCPionScoreComparison.png");
    draw_track_histogram(hMuonWCPrScore, hProtonWCPrScore, hCpiWCPrScore, "Proton Score for Muon, Proton, and Charged Pion Tracks (Wirecell)", "Proton Score", "outputs/WCProtonScoreComparison.png");
    draw_track_histogram(hMuonWCMuScorePost, hProtonWCMuScore, hCpiWCMuScore, "Muon Score for Muon, Proton, and Charged Pion Tracks (Wirecell) After Preselection", "Muon Score", "outputs/WCMuonScoreComparisonPost.png");

    draw_trackScore_histogram(hMuTrackScore, hPrTrackScore, hCpiTrackScore, hPhTrackScore, hElTrackScore, "Pandora Track Score Distribution", "Track Score", "outputs/TrackScoreComp.png", false);
    draw_trackScore_histogram(hMuTrackScoreNumuCC, hPrTrackScoreNumuCC, hCpiTrackScoreNumuCC, hPhTrackScoreNumuCC, hElTrackScoreNumuCC, "Pandora Track Score Distribution for Tracks in Numu CC Events", "Track Score", "outputs/TrackScoreNumuCCComp.png", false);

    draw_shrScore_histogram(hMuShrScore, hPrShrScore, hCpiShrScore, hPhShrScore, hElShrScore, "Pandora Shower Score Distribution", "Shower Score", "outputs/ShowerScoreComp.png");
    draw_shrScore_histogram(hMuShrFrac, hPrShrFrac, hCpiShrFrac, hPhShrFrac, hElShrFrac, "Pandora Shower Fraction Distribution", "Shower Fraction", "outputs/ShowerFractionComp.png");
    draw_shrScore_histogram(hMuShrScoreNumuCC, hPrShrScoreNumuCC, hCpiShrScoreNumuCC, hPhShrScoreNumuCC, hElShrScoreNumuCC, "Pandora Shower Score Distribution for Showers in Numu CC Events", "Shower Score", "outputs/ShowerScoreNumuCCComp.png", false);
    draw_shrScore_histogram(hMuShrFracNumuCC, hPrShrFracNumuCC, hCpiShrFracNumuCC, hPhShrFracNumuCC, hElShrFracNumuCC, "Pandora Shower Fraction Distribution for Showers in Numu CC Events", "Shower Fraction", "outputs/ShowerFractionNumuCCComp.png", false);

    draw_track_histogram(hMuTrackLength, hCpiTrackLength, hPrTrackLength, "Track Length for Muon, Proton, and Charged Pion Tracks", "Track Length (cm)", "outputs/TrackLengthComparison.png");

    draw_shrScore_histogram(hMuNGID, hCpiNGID, hPrNGID, hPhNGID, hElNGID, "Neutrino Graph ID Distribution", "Neutrino Graph ID", "outputs/NGIDComparison.png");
    draw_shrScore_histogram(hMuNGIDNumuCC, hCpiNGIDNumuCC, hPrNGIDNumuCC, hPhNGIDNumuCC, hElNGIDNumuCC, "Neutrino Graph ID Distribution for Particles in Numu CC Events", "Neutrino Graph ID", "outputs/NGIDNumuCCComparison.png", false);

    //clean up
    delete hMuonMipFrac;
    delete hProtonMipFrac;
    delete hCpiMipFrac;
    delete hMuonHipFrac;
    delete hProtonHipFrac;
    delete hCpiHipFrac;
    delete hPhotonPhScore;
    delete hElectronPhScore;
    delete hMuonPiScore;
    delete hMuonMuScore;
    delete hMuonPrScore;
    delete hProtonPiScore;
    delete hProtonMuScore;
    delete hProtonPrScore;
    delete hCpiPiScore;
    delete hCpiMuScore;
    delete hCpiPrScore;
    delete hMuTrackScore;
    delete hCpiTrackScore;
    delete hPrTrackScore;
    delete hPhTrackScore;
    delete hElTrackScore;
    delete hMuTrackScoreNumuCC;
    delete hCpiTrackScoreNumuCC;
    delete hPrTrackScoreNumuCC;
    delete hPhTrackScoreNumuCC;
    delete hElTrackScoreNumuCC;
    
    inputFile->Close();

}