/*********************************
*
* cutFocusedSelection.C
*
* Author: Albrun Johnson
* Email: albrjohn@iu.edu
*
* Created: Dec 09 2025
*
* Description:
* 	Define selection and signal and find efficiency and purity.
*
*
***********************************/

#include <iostream>
#include <vector>
#include <numeric>
#include <iomanip>
#include <sstream>
#include <iterator>
#include <map>
#include <cmath>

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
#include "TH2D.h"
#include "TH2.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TGraph.h"
#include "THStack.h"


#include <stdexcept>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TLegend.h"

void draw_efficiency(const std::vector<double>& efficiencies,
                     const std::vector<double>& purities,
                     const std::vector<std::string>& cut_names,
                     const char* title,
                     const char* outputFileName)
{
    const int n = static_cast<int>(cut_names.size());
    if (n == 0 || efficiencies.size() != cut_names.size() ||
        purities.size() != cut_names.size()) {
        throw std::invalid_argument(
            "efficiencies, purities, and cut_names must have equal, nonzero sizes");
    }

    // Put each measurement at the center of its labeled category bin.
    std::vector<double> x(n);

    auto* canvas = new TCanvas("canvas", "Efficiency and Purity", 1000, 700);
    canvas->SetLeftMargin(0.12);
    canvas->SetRightMargin(0.18);  // reserve space for the legend
    canvas->SetBottomMargin(0.25); // room for rotated cut names
    canvas->SetTopMargin(0.10);

    // The histogram supplies categorical x-axis bins and labels.
    auto* frame = new TH1D("frame", title, n, 0, n);
    frame->SetDirectory(nullptr);
    frame->SetStats(false);
    frame->SetMinimum(0.0);
    frame->SetMaximum(1.0);
    frame->GetXaxis()->SetTitle("");
    frame->GetYaxis()->SetTitle("Efficiency / Purity");
    frame->GetYaxis()->SetTitleOffset(1.2);
    frame->GetXaxis()->SetLabelSize(0.03);
    frame->GetXaxis()->SetLabelOffset(0.015);

    for (int i = 0; i < n; ++i) {
        frame->GetXaxis()->SetBinLabel(i + 1, cut_names[i].c_str());
        x[i] = i + 0.5;
    }
    frame->GetXaxis()->LabelsOption("v"); // vertical category labels
    frame->Draw("AXIS");

    auto* graph_e = new TGraph(n, x.data(), efficiencies.data());
    graph_e->SetMarkerStyle(21);
    graph_e->SetMarkerSize(1.0);
    graph_e->SetLineWidth(2);
    graph_e->SetLineColor(kBlue);
    graph_e->SetMarkerColor(kBlue);
    graph_e->Draw("LP SAME");

    auto* graph_p = new TGraph(n, x.data(), purities.data());
    graph_p->SetMarkerStyle(22);
    graph_p->SetMarkerSize(1.0);
    graph_p->SetLineWidth(2);
    graph_p->SetLineColor(kRed);
    graph_p->SetMarkerColor(kRed);
    graph_p->Draw("LP SAME");

    auto* legend = new TLegend(0.85, 0.78, 0.98, 0.88);
    legend->SetTextSize(0.025);
    legend->SetEntrySeparation(0.2);
    legend->SetMargin(0.25);
    legend->SetBorderSize(0);
    legend->AddEntry(graph_e, "Efficiency", "lp");
    legend->AddEntry(graph_p, "Purity", "lp");
    legend->Draw();

    canvas->SaveAs(outputFileName);
}

TH2D* create_pid_matrix(TString name, TString title){

    std::vector<TString> truth_labels = { "e", "#gamma", "#mu", "#pi^{#pm}", "p" };
    std::vector<TString> reco_labels = { "(e)", "#gamma", "#mu", "#pi^{#pm}", "(p)" };

    TH2D* hMatrix = new TH2D(name, title, reco_labels.size(), 0, reco_labels.size(), truth_labels.size(), 0, truth_labels.size());

    for (int i=0; i<truth_labels.size(); ++i) {
        hMatrix->GetYaxis()->SetBinLabel(i + 1, truth_labels[i]);
    }
    for (int j=0; j<reco_labels.size(); ++j) {
        hMatrix->GetXaxis()->SetBinLabel(j + 1, reco_labels[j]);
    }

    return hMatrix;
    
}

int truthBin(int pdg){

    pdg = std::abs(pdg);

    if (pdg == 13) return 3; // muon
    else if (pdg == 22) return 2; // photon
    else if (pdg == 211) return 4; // charged pion
    else if (pdg == 2212) return 5; // proton
    else if (pdg == 11) return 1; // electron
    else return -1; // other

}

int recoBin(int reco_type){

    // 1  = electron, 2 = gamma, 3 = muon, 4 = pion, 5 = proton
    return reco_type;
}

void draw_matrix(TH2D* hMatrix, const char* title, const char* outputFileName, bool normalize_row = false, bool normalize_col = false){

    if(!hMatrix) {
        std::cerr << "Error: hMatrix is null." << std::endl;
        return;
    }

    // Set style
    gStyle->SetOptStat(0);

    if (normalize_row) {
        // Normalize each row to get purity
        for (int x = 1; x <= hMatrix->GetNbinsX(); ++x) {
            double sum = 0.0;
            for (int y = 1; y <= hMatrix->GetNbinsY(); ++y) {
                sum += hMatrix->GetBinContent(x, y);
            }
            if (sum > 0) {
                for (int y = 1; y <= hMatrix->GetNbinsY(); ++y) {
                    double content = hMatrix->GetBinContent(x, y) / sum;
                    hMatrix->SetBinContent(x, y, content);
                }
            }
        }
    }

    if (normalize_col) {
        // Normalize each column to get efficiency
        for (int y = 1; y <= hMatrix->GetNbinsY(); ++y) {
            double sum = 0.0;
            for (int x = 1; x <= hMatrix->GetNbinsX(); ++x) {
                sum += hMatrix->GetBinContent(x, y);
            }
            if (sum > 0) {
                for (int x = 1; x <= hMatrix->GetNbinsX(); ++x) {
                    double content = hMatrix->GetBinContent(x, y) / sum;
                    hMatrix->SetBinContent(x, y, content);
                }
            }
        }
    }

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", "PID Matrix", 800, 700);

    canvas->SetRightMargin(0.15); // Make room for color palette
    canvas->SetBottomMargin(0.15); // Make room for axis labels

    // Draw the matrix with text
    hMatrix->SetTitle(title);
    hMatrix->GetXaxis()->CenterLabels();
    hMatrix->GetYaxis()->CenterLabels();
    hMatrix->GetXaxis()->SetTitleOffset(1.2);
    hMatrix->GetYaxis()->SetTitleOffset(1.2);

    if (normalize_row || normalize_col){
        hMatrix->SetMaximum(1.0);
    }

    hMatrix->Draw("COLZ TEXT");

    canvas->Update(); // Update to get the correct axis ranges for the palette

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;
}

void draw_stacked_hist(const std::map<TString, TH1F*>& histograms, const char* title, const char* variable, const char* outputFileName, double wpot = 1.0){

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", title, 1100, 700);
    canvas->SetRightMargin(0.35);

    // Create stack
    THStack* stack = new THStack("stack", title);

    TH1F* hist = nullptr;
    double total_integral = 0.0;

    // Add histograms to stack, filling signal first to ensure it is on top, and scale by POT
    for (const auto& pair : histograms) {
        pair.second->Scale(wpot);
        hist = pair.second;
        std::string title = pair.second->GetTitle();
        if (title.find("Signal") != std::string::npos){
            stack->Add(hist);
            total_integral += hist->Integral();
        }
    }
    for (const auto& pair : histograms) {
        std::string title = pair.second->GetTitle();
        if (title.find("Signal") == std::string::npos){
            stack->Add(pair.second);
            total_integral += pair.second->Integral();
        }
    }

    // Draw stack
    stack->Draw("HIST");

    // Set axis titles and limits
    stack->SetTitle(title);
    stack->GetXaxis()->SetTitle(variable);
    stack->GetYaxis()->SetTitle("Counts");
    stack->GetYaxis()->SetRangeUser(0, stack->GetMaximum() * 1.2);

    // Create legend
    TLegend* legend = new TLegend(0.68, 0.3, 0.99, 0.84);
    legend->SetTextFont(42);
    legend->SetTextSize(0.03);
    legend->SetBorderSize(0);
    legend->SetFillColor(kWhite);
    legend->SetFillStyle(1001);
    //legend->SetNColumns(2);
    for (const auto& pair : histograms) {
        std::string title = pair.second->GetTitle();
        float pct = (pair.second->Integral() / total_integral) * 100;
        if (title.find("Signal") != std::string::npos) {
            legend->AddEntry(pair.second, pair.first + Form(" (%.1f%%)", pct), "f");
        }
    }
    for (const auto& pair : histograms) {
        std::string title = pair.second->GetTitle();
        if (title.find("Signal") == std::string::npos) {
            float pct = (pair.second->Integral() / total_integral) * 100;
            legend->AddEntry(pair.second, pair.first + Form(" (%.1f%%)", pct), "f");
        }
    }
    legend->Draw();

    canvas->Update();

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;
}

std::map<TString, TH1F*> create_stack_hist_cat(const TString& varName, int nbins, double xmin, double xmax){
    std::map<TString, TH1F*> histMap;

    struct Category {TString name; int color;};

    std::vector<Category> categories = {
        {"Signal", kRed+1},
        {"Unknown", kGray+1},
        {"OOFV", kOrange},
        {"NC1#pi^{+/-}1#pi^{0}", kBlue},
        {"NCOther", kCyan+1},
        {"CC#nu_{e}", kGreen+2},
        {"CCOther", kGreen-3},
        {"CC2#pi^{+/-}1#pi^{0}", kMagenta},
        {"CC1#pi^{+/-}2#pi^{0}", kViolet},
        {"CC1#pi^{+/-}0#pi^{0}", kAzure+1},
        {"CC0#pi^{+/-}1#pi^{0}", kPink+1},
        {"CC0#pi", kYellow+2}

    };

    for (const auto& cat : categories){
        TString histName = "h" + cat.name + varName;

        TH1F* hist = new TH1F(histName, cat.name, nbins, xmin, xmax);
        hist->SetFillColor(cat.color);
        hist->SetLineColor(kBlack);
        hist->SetLineWidth(1);

        histMap[cat.name] = hist;
    }

    return histMap;

}


std::map<TString, TH1F*> create_stack_hist_mode(const TString& varName, int nbins, double xmin, double xmax){
    std::map<TString, TH1F*> histMap;

    struct Category {TString name; int color;};

    std::vector<Category> categories = {
        //{"QE", kRed+1},
        {"RES", kBlue+1},
        {"DIS", kGreen+2},
        //{"COH", kMagenta},
        //{"MEC", kViolet},
        {"Other", kGray+1}

    };

    for (const auto& cat : categories){
        TString histName = "h" + cat.name + varName;

        TH1F* hist = new TH1F(histName, cat.name, nbins, xmin, xmax);
        hist->SetFillColor(cat.color);
        hist->SetLineColor(kBlack);
        hist->SetLineWidth(1);

        histMap[cat.name] = hist;
    }

    return histMap;

}

void cutFocusedSelection (const char* inputFileName, const char* outputFileName, const char* inputDirectoryName = "nuselection", const char* inputTreeName = "NeutrinoSelectionFilter",
                    const char* lanternDirectoryName = "lantern", const char* lanternTreeName = "EventTree", const char* wirecellDirectoryName = "wcpselection", const char* wirecellTreeName1 = "T_PFeval",
                    const char* wirecellTreeName2 = "T_eval", const char* wirecellTreeName3 = "T_pot", const char* wirecellTreeName4 = "T_KINEvars", const char* wirecellTreeName5 = "T_spacepoints",
                    const char* wirecellTreeName6 = "T_BDTvars") {
    
    // General plotting options
    //gStyle->SetOptTitle(0);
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

    TTree* wirecellTree6 = (TTree*)wirecellDir->Get(wirecellTreeName6);
    if (!wirecellTree6){
        std::cerr << "Error: Could not find TTree " << wirecellTreeName6 << std::endl;
        return;
    }

    //create output file
    TFile* outputFile = new TFile(outputFileName, "RECREATE");
    if (!outputFile || outputFile->IsZombie()) {
        std::cerr << "Error: Could not create output file " << outputFileName << std::endl;
        return;
    }

    // Boundaries of the neutrino vertex fiducial volume (cm)
    // This is handled the same way for reco and in MC
    constexpr double FV_X_MIN =   10.0;
    constexpr double FV_X_MAX =  246.0;

    constexpr double FV_Y_MIN = -101.0;  
    constexpr double FV_Y_MAX =  101.0;

    constexpr double FV_Z_MIN =   10.0;
    constexpr double FV_Z_MAX =  986.0;

    // A few helpful dummy constants
    constexpr float BOGUS = 9999.;
    constexpr int BOGUS_INT = 9999;
    constexpr int BOGUS_INDEX = -1;
    constexpr float LOW_FLOAT = -1e30;
    constexpr float DEFAULT_WEIGHT = 1.;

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
    

    constexpr float CHARGED_PI_MOM_CUT = 0.100; // GeV/c
    constexpr float TRACK_SCORE_CUT = 0.5;
    constexpr float CHARGED_PI_MIP_CUT = 0.5; //greater than
    constexpr float CHARGED_PI_HIP_CUT = 0.24; //smaller than
    constexpr float PION_MIN_LENGTH_CUT = 5.; // cm
    constexpr float PION_MAX_LENGTH_CUT = 200.; // cm
    constexpr float CHARGED_PI_SCORE_CUT = 0.64; //greater than

    constexpr float NEUTRAL_PI_MOM_CUT = 0.; // GeV/c
    constexpr float NEUTRAL_PI_SHOWER_SCORE_CUT = 0.2; //less than
    constexpr float NEUTRAL_PI_VTX_ALIGNMENT_CUT = 0.8;
    constexpr float NEUTRAL_PI_CONV_DIST_CUT = 3.; // cm 
    constexpr float NEUTRAL_PI_CONV_DIST_CUT_1 = 110.; // cm 
    constexpr float NEUTRAL_PI_CONV_DIST_CUT_2 = 120.; // cm 
    constexpr float NEUTRAL_PI_SHR1_ENERGY_CUT = 0.020; // GeV
    constexpr float NEUTRAL_PI_SHR2_ENERGY_CUT = 0.02; // GeV
    constexpr float NEUTRAL_PI_ENERGY_CUT = 0.07; // GeV
    constexpr float NEUTRAL_PI_SHR_DEDX_CUT = 1.; // MeV/cm
    constexpr float SHOWER_TRK_LEN_CUT = 250.; // cm
    constexpr float SHOWER_OPEN_ANGLE_CUT = 174; // degrees
    constexpr float SHOWER_SUBCLUSTER_CUT = 5.;
    constexpr float SHOWER_PHOTON_SCORE_CUT = 0.6; //greater than
    constexpr float NEUTRAL_PI_INVARM_MIN_CUT = 0.04; // GeV/c^2
    constexpr float NEUTRAL_PI_INVARM_MAX_CUT = 0.27; // GeV/c^2
    constexpr float NEUTRAL_PI_ONESHR_DEDX_CUT = 2.5; // MeV/cm, if only one shower passes selection, apply tighter dedx cut to try to select pi0 showers and reject single photon showers
    constexpr float NEUTRAL_PI_ONESHR_ENERGY_CUT = 0.15; // GeV, if only one shower passes selection, apply energy cut to try to select pi0 showers and reject single photon showers


    // Mass values from GENIE v3.0.6
    constexpr double TARGET_MASS = 37.215526; // 40Ar, GeV
    constexpr double NEUTRON_MASS = 0.93956541; // GeV
    constexpr double PROTON_MASS = 0.93827208; // GeV
    constexpr double MUON_MASS = 0.10565837; // GeV
    constexpr double PI_PLUS_MASS = 0.13957000; // GeV
    constexpr double PI_ZERO_MASS = 0.13497680; // GeV

    constexpr double full_pot = 1.3e21; // POT in full dataset, used for scaling histograms to expected counts in full dataset

    //declare pointers for branches we will use
    //pandora variables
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

    Float_t weightSpline_Tune = 1.0;
    Float_t hA2025reweight = 1.0;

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
    std::vector<Float_t>* shr_px = nullptr;
    std::vector<Float_t>* shr_py = nullptr;
    std::vector<Float_t>* shr_pz = nullptr;
    std::vector<Float_t>* shr_id = nullptr;
    std::vector<Int_t>* nuGraph_score = nullptr;

    //lantern variables

    //general reco
    Int_t foundVertex = 0;
    Float_t vtx_x = 0;
    Float_t vtx_y = 0;
    Float_t vtx_z = 0;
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
    TTree* potTree = dynamic_cast<TTree*>(inputFile->Get("nuselection/SubRun"));
    if (!potTree) {
        std::cerr << "Could not find nuselection/SubRun" << std::endl;
        return;
    }

    Float_t potEvent = 0.0;
    potTree->SetBranchAddress("pot", &potEvent);

    double pot = 0.0;
    for (Long64_t i = 0; i < potTree->GetEntries(); ++i) {
        potTree->GetEntry(i);
        pot += potEvent;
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
    Int_t kine_pi0_flag = 0;
    Float_t kine_pi0_mass = 0;
    Float_t kine_pi0_e1 = 0;
    Float_t kine_pi0_e2 = 0;
    Float_t kine_pi0_theta1 = 0;
    Float_t kine_pi0_theta2 = 0;
    Float_t kine_pi0_openangle = 0;
    Float_t kine_pi0_conv1_dist = 0;
    Float_t kine_pi0_conv2_dist = 0;

    //bdt vars
    Float_t bdt_numu_score = 0;
    Float_t numu_cc_flag = 0;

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
    Int_t reco_mother[kMaxTracks] = {};
    


    //set branch addresses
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

    inputTree->SetBranchAddress("weightSplineTimesTune", &weightSpline_Tune);
    inputTree->SetBranchAddress("hA2025reweight", &hA2025reweight);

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
    inputTree->SetBranchAddress("shr_px_v", &shr_px);
    inputTree->SetBranchAddress("shr_py_v", &shr_py);
    inputTree->SetBranchAddress("shr_pz_v", &shr_pz);
    inputTree->SetBranchAddress("shr_pfp_id_v", &shr_id);
    inputTree->SetBranchAddress("pfng2semlabel", &nuGraph_score);

    lanternTree->SetBranchAddress("foundVertex", &foundVertex);
    lanternTree->SetBranchAddress("vtxX", &vtx_x);
    lanternTree->SetBranchAddress("vtxY", &vtx_y);
    lanternTree->SetBranchAddress("vtxZ", &vtx_z);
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
    wirecellTree4->SetBranchAddress("kine_pio_flag", &kine_pi0_flag);
    wirecellTree4->SetBranchAddress("kine_pio_mass", &kine_pi0_mass);
    wirecellTree4->SetBranchAddress("kine_pio_energy_1", &kine_pi0_e1);
    wirecellTree4->SetBranchAddress("kine_pio_energy_2", &kine_pi0_e2);
    wirecellTree4->SetBranchAddress("kine_pio_theta_1", &kine_pi0_theta1);
    wirecellTree4->SetBranchAddress("kine_pio_theta_2", &kine_pi0_theta2);
    wirecellTree4->SetBranchAddress("kine_pio_angle", &kine_pi0_openangle);
    wirecellTree4->SetBranchAddress("kine_pio_dis_1", &kine_pi0_conv1_dist);
    wirecellTree4->SetBranchAddress("kine_pio_dis_2", &kine_pi0_conv2_dist);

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
    wirecellTree1->SetBranchAddress("reco_mother", &reco_mother);

    //bdt vars
    wirecellTree6->SetBranchAddress("numu_score", &bdt_numu_score);
    wirecellTree6->SetBranchAddress("numu_cc_flag", &numu_cc_flag);

    //create output tree
    TTree* outputTree = new TTree("outputTree", "Output Tree");

    //declare variables to save to output tree
    Int_t output_signal = 0;
    Int_t output_pand_selected = 0;
    Int_t output_lant_selected = 0;
    Int_t output_wc_selected = 0;
    Int_t output_either_selected = 0;

    bool output_unknown = false;
    bool output_oofv = false;
    bool output_nc1cpi1npi = false;
    bool output_ncother = false;
    bool output_ccnue = false;
    bool output_ccother = false;
    bool output_cc2cpi1npi = false;
    bool output_cc1cpi2npi = false;
    bool output_cc1cpi0npi = false;
    bool output_CC0cpi1npi = false;
    bool output_cc0pi = false;

    bool output_is_qe = false;
    bool output_is_res = false;
    bool output_is_dis = false;
    bool output_is_coh = false;
    bool output_is_mec = false;
    bool output_is_other_mode = false;

    Float_t output_nuE = 0;
    Float_t output_true_mu_E = 0;
    Float_t output_true_cpi_E = 0;
    Float_t output_true_npi_E = 0;
    Float_t output_true_mu_mom = 0;
    Float_t output_true_cpi_mom = 0;
    Float_t output_true_npi_mom = 0;

    Float_t output_mu_p_pand = 0;
    Float_t output_mu_p_lant = 0;
    Float_t output_mu_p_wc = 0;
    Float_t output_cpi_p_pand = 0;
    Float_t output_cpi_p_lant = 0;
    Float_t output_cpi_p_wc = 0;
    Float_t output_npi_p_pand = 0;
    Float_t output_npi_p_lant = 0;
    Float_t output_npi_p_wc = 0;
    Float_t output_mu_E_pand = 0;
    Float_t output_mu_E_lant = 0;
    Float_t output_mu_E_wc = 0;
    Float_t output_cpi_E_pand = 0;
    Float_t output_cpi_E_lant = 0;
    Float_t output_cpi_E_wc = 0;
    Float_t output_npi_E_pand = 0;
    Float_t output_npi_E_lant = 0;
    Float_t output_npi_E_wc = 0;


    std::vector<Int_t> pand_muon_true_pdg;
    std::vector<Int_t> pand_photon_true_pdg;
    std::vector<Int_t> pand_charged_pi_true_pdg;
    std::vector<Int_t> lant_muon_true_pdg;
    std::vector<Int_t> lant_charged_pi_true_pdg;
    std::vector<Int_t> lant_photon_true_pdg;
    std::vector<Int_t> wc_muon_true_pdg;
    std::vector<Int_t> wc_charged_pi_true_pdg;
    std::vector<Int_t> wc_photon_true_pdg;

    outputTree->Branch("signal", &output_signal, "signal/I");
    outputTree->Branch("pand_selected", &output_pand_selected, "pand_selected/I");
    outputTree->Branch("lant_selected", &output_lant_selected, "lant_selected/I");
    outputTree->Branch("either_selected", &output_either_selected, "either_selected/I");
    outputTree->Branch("unknown", &output_unknown, "unknown/O");
    outputTree->Branch("oofv", &output_oofv, "oofv/O");
    outputTree->Branch("nc1cpi1npi", &output_nc1cpi1npi, "nc1cpi1npi/O");
    outputTree->Branch("ncother", &output_ncother, "ncother/O");
    outputTree->Branch("ccnue", &output_ccnue, "ccnue/O");
    outputTree->Branch("ccother", &output_ccother, "ccother/O");
    outputTree->Branch("cc2cpi1npi", &output_cc2cpi1npi, "cc2cpi1npi/O");
    outputTree->Branch("cc1cpi2npi", &output_cc1cpi2npi, "cc1cpi2npi/O");
    outputTree->Branch("cc1cpi0npi", &output_cc1cpi0npi, "cc1cpi0npi/O");
    outputTree->Branch("CC0cpi1npi", &output_CC0cpi1npi, "CC0cpi1npi/O");
    outputTree->Branch("cc0pi", &output_cc0pi, "cc0pi/O");
    outputTree->Branch("is_qe", &output_is_qe, "is_qe/O");
    outputTree->Branch("is_res", &output_is_res, "is_res/O");
    outputTree->Branch("is_dis", &output_is_dis, "is_dis/O");
    outputTree->Branch("is_coh", &output_is_coh, "is_coh/O");
    outputTree->Branch("is_mec", &output_is_mec, "is_mec/O");
    outputTree->Branch("is_other_mode", &output_is_other_mode, "is_other_mode/O");
    outputTree->Branch("nuE", &output_nuE, "nuE/F");
    outputTree->Branch("true_mu_E", &output_true_mu_E, "true_mu_E/F");
    outputTree->Branch("true_cpi_E", &output_true_cpi_E, "true_cpi_E/F");
    outputTree->Branch("true_npi_E", &output_true_npi_E, "true_npi_E/F");
    outputTree->Branch("true_mu_mom", &output_true_mu_mom, "true_mu_mom/F");
    outputTree->Branch("true_cpi_mom", &output_true_cpi_mom, "true_cpi_mom/F");
    outputTree->Branch("true_npi_mom", &output_true_npi_mom, "true_npi_mom/F");
    outputTree->Branch("mu_p_pand", &output_mu_p_pand, "mu_p_pand/F");
    outputTree->Branch("mu_p_lant", &output_mu_p_lant, "mu_p_lant/F");
    outputTree->Branch("cpi_p_pand", &output_cpi_p_pand, "cpi_p_pand/F");
    outputTree->Branch("cpi_p_lant", &output_cpi_p_lant, "cpi_p_lant/F");
    outputTree->Branch("npi_p_pand", &output_npi_p_pand, "npi_p_pand/F");
    outputTree->Branch("npi_p_lant", &output_npi_p_lant, "npi_p_lant/F");
    outputTree->Branch("mu_E_pand", &output_mu_E_pand, "mu_E_pand/F");
    outputTree->Branch("mu_E_lant", &output_mu_E_lant, "mu_E_lant/F");
    outputTree->Branch("cpi_E_pand", &output_cpi_E_pand, "cpi_E_pand/F");
    outputTree->Branch("cpi_E_lant", &output_cpi_E_lant, "cpi_E_lant/F");
    outputTree->Branch("npi_E_pand", &output_npi_E_pand, "npi_E_pand/F");
    outputTree->Branch("npi_E_lant", &output_npi_E_lant, "npi_E_lant/F");
    outputTree->Branch("pand_muon_true_pdg", &pand_muon_true_pdg);
    outputTree->Branch("pand_photon_true_pdg", &pand_photon_true_pdg);
    outputTree->Branch("pand_charged_pi_true_pdg", &pand_charged_pi_true_pdg);
    outputTree->Branch("lant_muon_true_pdg", &lant_muon_true_pdg);
    outputTree->Branch("lant_photon_true_pdg", &lant_photon_true_pdg);
    outputTree->Branch("lant_charged_pi_true_pdg", &lant_charged_pi_true_pdg);
    outputTree->Branch("wc_muon_true_pdg", &wc_muon_true_pdg);
    outputTree->Branch("wc_photon_true_pdg", &wc_photon_true_pdg);
    outputTree->Branch("wc_charged_pi_true_pdg", &wc_charged_pi_true_pdg);

    //variables to help with efficiency/purity calculation
    bool signal = false;
    bool either_selected = false;
    bool pand_selected = false;
    bool lant_selected = false;
    bool wc_selected = false;
    
    bool presel_pand = false;
    bool presel_lant = false;
    bool presel_wc = false;

    //background categorization variables
    bool unknown = false;
    bool oofv = false;
    bool nc1cpi1npi = false;
    bool ncother = false;
    bool ccnue = false;
    bool ccother = false;
    bool cc2cpi1npi = false;
    bool cc1cpi2npi = false;
    bool cc1cpi0npi = false;
    bool CC0cpi1npi = false;
    bool cc0pi = false;

    //interaction mode
    bool is_qe = false;
    bool is_res = false;
    bool is_dis = false;
    bool is_coh = false;
    bool is_mec = false;
    bool is_other_mode = false;

    double n_signal = 0;
    double n_pand_selected = 0;
    double n_lant_selected = 0;
    double n_wc_selected = 0;
    double either_selected_count = 0;


    double numu_pand_tp = 0;
    double numu_pand_fp = 0;
    double numu_pand_fn = 0;
    double fv_pand_tp = 0;
    double fv_pand_fp = 0;
    double fv_pand_fn = 0;
    double mipTracks_pand_tp = 0;
    double mipTracks_pand_fp = 0;
    double mipTracks_pand_fn = 0;
    double muon_pand_tp = 0;
    double muon_pand_fp = 0;
    double muon_pand_fn = 0;
    double muon_energy_pand_tp = 0;
    double muon_energy_pand_fp = 0;
    double muon_energy_pand_fn = 0;
    double muon_track_pand_tp = 0;
    double muon_track_pand_fp = 0;
    double muon_track_pand_fn = 0;
    double pipm_pand_tp = 0;
    double pipm_pand_fp = 0;
    double pipm_pand_fn = 0;
    double pipm_contained_pand_tp = 0;
    double pipm_contained_pand_fp = 0;
    double pipm_contained_pand_fn = 0;
    double pipm_energy_pand_tp = 0;
    double pipm_energy_pand_fp = 0;
    double pipm_energy_pand_fn = 0;
    double pipm_track_pand_tp = 0;
    double pipm_track_pand_fp = 0;
    double pipm_track_pand_fn = 0;
    double pipm_one_pand_tp = 0;
    double pipm_one_pand_fp = 0;
    double pipm_one_pand_fn = 0;
    double pi0_pand_tp = 0;
    double pi0_pand_fp = 0;
    double pi0_pand_fn = 0;

    double numu_lant_tp = 0;
    double numu_lant_fp = 0;
    double numu_lant_fn = 0;
    double fv_lant_tp = 0;
    double fv_lant_fp = 0;
    double fv_lant_fn = 0;
    double mipTracks_lant_tp = 0;
    double mipTracks_lant_fp = 0;
    double mipTracks_lant_fn = 0;
    double muon_lant_tp = 0;
    double muon_lant_fp = 0;
    double muon_lant_fn = 0;
    double muon_energy_lant_tp = 0;
    double muon_energy_lant_fp = 0;
    double muon_energy_lant_fn = 0;
    double muon_track_lant_tp = 0;
    double muon_track_lant_fp = 0;
    double muon_track_lant_fn = 0;
    double pipm_lant_tp = 0;
    double pipm_lant_fp = 0;
    double pipm_lant_fn = 0;
    double pipm_contained_lant_tp = 0;
    double pipm_contained_lant_fp = 0;
    double pipm_contained_lant_fn = 0;
    double pipm_energy_lant_tp = 0;
    double pipm_energy_lant_fp = 0;
    double pipm_energy_lant_fn = 0;
    double pipm_track_lant_tp = 0;
    double pipm_track_lant_fp = 0;
    double pipm_track_lant_fn = 0;
    double pipm_one_lant_tp = 0;
    double pipm_one_lant_fp = 0;
    double pipm_one_lant_fn = 0;
    double pi0_lant_tp = 0;
    double pi0_lant_fp = 0;
    double pi0_lant_fn = 0;

    double numu_wc_tp = 0;
    double numu_wc_fp = 0;
    double numu_wc_fn = 0;
    double fv_wc_tp = 0;
    double fv_wc_fp = 0;
    double fv_wc_fn = 0;
    double mipTracks_wc_tp = 0;
    double mipTracks_wc_fp = 0;
    double mipTracks_wc_fn = 0;
    double muon_wc_tp = 0;
    double muon_wc_fp = 0;
    double muon_wc_fn = 0;
    double muon_energy_wc_tp = 0;
    double muon_energy_wc_fp = 0;
    double muon_energy_wc_fn = 0;
    double muon_track_wc_tp = 0;
    double muon_track_wc_fp = 0;
    double muon_track_wc_fn = 0;
    double pipm_wc_tp = 0;
    double pipm_wc_fp = 0;
    double pipm_wc_fn = 0;
    double pipm_contained_wc_tp = 0;
    double pipm_contained_wc_fp = 0;
    double pipm_contained_wc_fn = 0;
    double pipm_energy_wc_tp = 0;
    double pipm_energy_wc_fp = 0;
    double pipm_energy_wc_fn = 0;
    double pipm_track_wc_tp = 0;
    double pipm_track_wc_fp = 0;
    double pipm_track_wc_fn = 0;
    double pipm_one_wc_tp = 0;
    double pipm_one_wc_fp = 0;
    double pipm_one_wc_fn = 0;
    double pi0_wc_tp = 0;
    double pi0_wc_fp = 0;
    double pi0_wc_fn = 0;
    double pi0_mass_wc_tp = 0;
    double pi0_mass_wc_fp = 0;
    double pi0_mass_wc_fn = 0;
    double pi0_openangle_wc_tp = 0;
    double pi0_openangle_wc_fp = 0;
    double pi0_openangle_wc_fn = 0;
    double pi0_conv_dist_wc_tp = 0;
    double pi0_conv_dist_wc_fp = 0;
    double pi0_conv_dist_wc_fn = 0;

    double either_tp = 0;
    double either_fp = 0;
    double either_fn = 0;


    //parameters for pid purity and efficiency calculation
    double n_true_muons = 0;
    double n_true_cpis = 0;
    double n_true_npis = 0;
    double n_true_muons_pand = 0;
    double n_true_cpis_pand = 0;
    double n_true_npis_pand = 0;
    double n_true_muons_lant = 0;
    double n_true_cpis_lant = 0;
    double n_true_npis_lant = 0;
    double n_true_muons_either = 0;
    double n_true_cpis_either = 0;
    double n_true_npis_either = 0;
    double n_true_muons_hybrid = 0;
    double n_true_cpis_hybrid = 0;
    double n_true_npis_hybrid = 0;
    double n_true_muons_wc = 0;
    double n_true_cpis_wc = 0;
    double n_true_npis_wc = 0;


    //create histograms
    
    auto pandNuE = create_stack_hist_cat("PandNuE", 25, 0.0, 5.0);
    auto lantNuE = create_stack_hist_cat("LantNuE", 25, 0.0, 5.0);
    auto eitherNuE = create_stack_hist_cat("EitherNuE", 25, 0.0, 5.0);
    auto trueNuE = create_stack_hist_mode("TrueNuE", 25, 0.0, 5.0);
    auto hybridNuE = create_stack_hist_cat("HybridNuE", 25, 0.0, 5.0);
    auto WCNuE = create_stack_hist_cat("WCNuE", 25, 0.0, 5.0);

    auto pandCpiMom = create_stack_hist_cat("PandCpiMom", 20, 0.0, 1.0);
    auto lantCpiMom = create_stack_hist_cat("LantCpiMom", 20, 0.0, 1.0);
    auto WCCpiMom = create_stack_hist_cat("WCCpiMom", 20, 0.0, 1.0);

    auto pandNpiMom = create_stack_hist_cat("PandNpiMom", 20, 0.0, 1.0);
    auto lantNpiMom = create_stack_hist_cat("LantNpiMom", 20, 0.0, 1.0);
    auto WCNpiMom = create_stack_hist_cat("WCNpiMom", 20, 0.0, 1.0);

    auto pandTrueCpiMom = create_stack_hist_cat("PandTrueCpiMom", 20, 0.0, 1.0);
    auto lantTrueCpiMom = create_stack_hist_cat("LantTrueCpiMom", 20, 0.0, 1.0);
    auto WCTrueCpiMom = create_stack_hist_cat("WCTrueCpiMom", 20, 0.0, 1.0);

    auto pandTrueNpiMom = create_stack_hist_cat("PandTrueNpiMom", 20, 0.0, 1.0);
    auto lantTrueNpiMom = create_stack_hist_cat("LantTrueNpiMom", 20, 0.0, 1.0);
    auto WCTrueNpiMom = create_stack_hist_cat("WCTrueNpiMom", 20, 0.0, 1.0);


    //loop over events
    Long64_t nEntries = inputTree->GetEntries();
    std::cout << "Total number of entries: " << nEntries << std::endl;
    for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry) {

        if (iEntry % 1000 == 0) std::cout << "Processing entry " << iEntry << " / " << nEntries << std::endl;

        inputTree->GetEntry(iEntry);
        lanternTree->GetEntry(iEntry);
        wirecellTree1->GetEntry(iEntry);
        wirecellTree2->GetEntry(iEntry);
        wirecellTree4->GetEntry(iEntry);
        wirecellTree6->GetEntry(iEntry);

        Float_t weight = weightSpline_Tune * hA2025reweight;
        if (!(std::isfinite(weight) && weight >= 0. && weight <= 30.)) weight = 1.0; //check for unphysical weight values and set to 1 if found

        // Reset signal and selected flags for each event
        signal = false;
        pand_selected = false;
        lant_selected = false;
        either_selected = false;
        wc_selected = false;

        presel_pand = false;
        presel_lant = false;
        presel_wc = false;

        unknown = false;
        oofv = false;
        nc1cpi1npi = false;
        ncother = false;
        ccnue = false;
        ccother = false;
        cc2cpi1npi = false;
        cc1cpi2npi = false;
        cc1cpi0npi = false;
        CC0cpi1npi = false;
        cc0pi = false;

        is_qe = false;
        is_res = false;
        is_dis = false;
        is_coh = false;
        is_mec = false;
        is_other_mode = false;

        // Determine if the event is signal based on truth information in (truth is the same for pandora and lantern));
        bool numu_cc = (nu_pdg == MUON_NEUTRINO && ccnc == 0);
        bool in_fv = (true_nu_vx > FV_X_MIN && true_nu_vx < FV_X_MAX &&
                      true_nu_vy > FV_Y_MIN && true_nu_vy < FV_Y_MAX &&
                      true_nu_vz > FV_Z_MIN && true_nu_vz < FV_Z_MAX);

        //process true particles to find number of pions and check momenta
        Int_t n_pi_plus = 0;
        Int_t n_pi_zero = 0;
        Int_t n_muons = 0;
        bool muon_mom_above_threshold = false;
        bool cPi_above_threshold = false;
        bool nPi_above_threshold = false;
        size_t nTrueParticles = true_pdg->size();
        bool true_muon = false;
        bool true_cpi = false;
        bool true_npi = false;

        //only look for true particles if numu CC and in FV to save time
        if (numu_cc && in_fv) {
            for (size_t i = 0; i < nTrueParticles; ++i){
                Int_t pdg = std::abs(true_pdg->at(i));
                if (pdg == MUON){
                    n_muons++;
                    Float_t px = true_px->at(i);
                    Float_t py = true_py->at(i);
                    Float_t pz = true_pz->at(i);
                    Float_t mom = std::sqrt(px*px + py*py + pz*pz);
                    if (mom >= MUON_P_MIN_MOM_CUT){
                        muon_mom_above_threshold = true;
                        output_true_mu_E = true_E->at(i);
                        output_true_mu_mom = mom;
                    }
                }
                else if (pdg == PI_PLUS){
                    n_pi_plus++;
                    Float_t px = true_px->at(i);
                    Float_t py = true_py->at(i);
                    Float_t pz = true_pz->at(i);
                    Float_t mom = std::sqrt(px*px + py*py + pz*pz);
                    if (mom >= CHARGED_PI_MOM_CUT){
                        cPi_above_threshold = true;
                        output_true_cpi_E = true_E->at(i);
                        output_true_cpi_mom = mom;
                    }
                }
                else if (pdg == PI_ZERO){
                    n_pi_zero++;
                    Float_t px = true_px->at(i);
                    Float_t py = true_py->at(i);
                    Float_t pz = true_pz->at(i);
                    Float_t mom = std::sqrt(px*px + py*py + pz*pz);
                    if (mom >= NEUTRAL_PI_MOM_CUT){
                        nPi_above_threshold = true;
                        output_true_npi_E = true_E->at(i);
                        output_true_npi_mom = mom;
                    }
                }
            }
        }

        if (numu_cc && in_fv && muon_mom_above_threshold){
            true_muon = true;
            n_true_muons+=weight;
        } 
        if (numu_cc && in_fv && n_pi_plus == 1 && cPi_above_threshold) {
            true_cpi = true;
            n_true_cpis+=weight;
        }
        if (numu_cc && in_fv && n_pi_zero == 1 && nPi_above_threshold) {
            true_npi = true;
            n_true_npis+=weight;
        }

        if (numu_cc && in_fv && n_pi_plus == 1 && n_pi_zero == 1 && muon_mom_above_threshold && cPi_above_threshold && nPi_above_threshold && n_muons == 1) {
            signal = true;
            n_signal+=weight;
            output_signal = 1;
            output_nuE = nu_e;
            if(interaction==RES){
                is_res = true;
                trueNuE["RES"]->Fill(nu_e, weight);
            }
            else if(interaction==QE){
                is_qe = true;
                trueNuE["Other"]->Fill(nu_e, weight);
            }
            else if(interaction==DIS){
                is_dis = true;
                trueNuE["DIS"]->Fill(nu_e, weight);
            }
            else if(interaction==COH){
                is_coh = true;
                trueNuE["Other"]->Fill(nu_e, weight);
            }
            else if(interaction==MEC){
                is_mec = true;
                trueNuE["Other"]->Fill(nu_e, weight);
            }
            else{
                is_other_mode = true;
                trueNuE["Other"]->Fill(nu_e, weight);
            }
        }


        //background categorization (only for events that are not signal)
        else if (nu_pdg != MUON_NEUTRINO && nu_pdg != ELECTRON_NEUTRINO && nu_pdg != TAU_NEUTRINO) {
            unknown = true;
        }
        else if (!in_fv) {
            oofv = true;
        }
        else if (ccnc == 1 && n_pi_plus == 1 && n_pi_zero == 1 && cPi_above_threshold && nPi_above_threshold) {
            nc1cpi1npi = true;
        }
        else if (ccnc == 1 && !(n_pi_plus == 1 && n_pi_zero == 1)) {
            ncother = true;
        }
        else if (ccnc == 0 && nu_pdg == ELECTRON_NEUTRINO) {
            ccnue = true;
        }
        else if (numu_cc && n_pi_plus == 2 && n_pi_zero == 1 && muon_mom_above_threshold && cPi_above_threshold && nPi_above_threshold) {
            cc2cpi1npi = true;
        }
        else if (numu_cc && n_pi_plus == 1 && n_pi_zero == 2 && muon_mom_above_threshold && cPi_above_threshold && nPi_above_threshold) {
            cc1cpi2npi = true;
        }
        else if (numu_cc && n_pi_plus == 1 && n_pi_zero == 0 && muon_mom_above_threshold && cPi_above_threshold) {
            cc1cpi0npi = true;
        }
        else if (numu_cc && n_pi_plus == 0 && n_pi_zero == 1 && muon_mom_above_threshold && nPi_above_threshold) {
            CC0cpi1npi = true;
        }
        else if (numu_cc && n_pi_plus == 0 && n_pi_zero == 0 && muon_mom_above_threshold) {
            cc0pi = true;
        }
        else if (ccnc == 0) {
            ccother = true;
        }


        // Apply selection criteria to determine if the event is selected with Pandora
        bool in_fv_reco_pand = (reco_nu_vx > FV_X_MIN && reco_nu_vx < FV_X_MAX &&
                            reco_nu_vy > FV_Y_MIN && reco_nu_vy < FV_Y_MAX &&
                            reco_nu_vz > FV_Z_MIN && reco_nu_vz < FV_Z_MAX);
        
        
        // Identify muon and pion candidates
        Int_t muon_candidate_idx_pand = BOGUS_INDEX;
        Int_t pion_candidate_idx_pand = BOGUS_INDEX;
        Int_t lead_shower_idx_pand = BOGUS_INDEX;
        Int_t sublead_shower_idx_pand = BOGUS_INDEX;
        float E_shr1_pand = 0;
        float E_shr2_pand = 0;
        Int_t n_cpions_pand = 0;
        Int_t n_npions_pand = 0;
        Int_t n_muons_pand = 0;
        Int_t n_showers_pand = 0;
        Int_t n_mips_pand = 0;
        Int_t n_photons_pand = 0;
        bool has_muon_pand = false;
        bool muon_energy_pass_pand = false;
        bool muon_track_pass_pand = false;

        size_t nReconstructedParticles = npfps;

        //muon candidate selection based on pandora
        std::vector<int> muon_candidate_indices_pand;
        std::vector<Float_t> muon_lengths;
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
            Int_t nugr_label = nuGraph_score->at(i);

            if (planehits_u <= 0 || planehits_v <= 0 || planehits_y <= 0) continue; //skip unphysical values or not well reconstructed particles

            if(gen != 2) continue; //only look at primary particles
            if(mip_frac > CHARGED_PI_MIP_CUT) n_mips_pand++;
            if(nugr_label == 2) n_showers_pand++;

            if (gen == 2 && trk_score_val > MUON_TRACK_SCORE_CUT && mip_frac > MUON_MIP_CUT && hip_frac < MUON_HIP_CUT){
                has_muon_pand = true;
                float E_mcs = std::sqrt(trkMomMuMCS*trkMomMuMCS + MUON_MASS*MUON_MASS);
                float E_range = std::sqrt(trkMomMuRange*trkMomMuRange + MUON_MASS*MUON_MASS);
                //if contained, use range energy; if not, use MCS energy and apply cut to help separate from misreconstructed tracks
                if (trkEndx > FV_X_MIN && trkEndx < FV_X_MAX && trkEndy > FV_Y_MIN && trkEndy < FV_Y_MAX && trkEndz > FV_Z_MIN && trkEndz < FV_Z_MAX){
                    if (E_range >= MUON_E_RANGE_MIN_CUT && E_range <= MUON_E_RANGE_MAX_CUT) {
                        //pass energy cuts
                        muon_candidate_indices_pand.push_back(i);
                        muon_lengths.push_back(trkLen);
                        n_muons_pand++;
                        output_mu_E_pand = E_range;
                        output_mu_p_pand = std::sqrt(E_range*E_range - MUON_MASS*MUON_MASS);
                        pand_muon_true_pdg.push_back(true_pdg);
                        muon_energy_pass_pand = true;
                        if (trkLen >= MUON_LENGTH_CUT && trkLen < MUON_UNCONTAINED_LENGTH_CUT) muon_track_pass_pand = true;

                    }
                    else continue; //fail energy cuts
                }
                else {
                    if (E_mcs >= MUON_E_MCS_MIN_CUT) {
                        //pass energy cut
                        muon_energy_pass_pand = true;
                        if (trkLen >= MUON_UNCONTAINED_LENGTH_CUT){
                            muon_track_pass_pand = true;
                            muon_candidate_indices_pand.push_back(i);
                            muon_lengths.push_back(trkLen);
                            n_muons_pand++;
                            output_mu_E_pand = E_mcs;
                            output_mu_p_pand = std::sqrt(E_mcs*E_mcs - MUON_MASS*MUON_MASS);
                            pand_muon_true_pdg.push_back(true_pdg);
                        }
                    }
                    else continue; //fail energy cut
                }
                
            }
        }

        //choose muon candidate with longest track length if multiple muon candidates, to help separate from misreconstructed tracks
        if (muon_candidate_indices_pand.size() > 1){
            int longest_idx = 0;
            int longest_length = 0;
            for (size_t i = 0; i < muon_candidate_indices_pand.size(); ++i){
                if (muon_lengths[i] > longest_length){
                    longest_length = muon_lengths[i];
                    longest_idx = i;
                }
            }
            muon_candidate_idx_pand = muon_candidate_indices_pand[longest_idx];
        }
        else if (muon_candidate_indices_pand.size() == 1){
            muon_candidate_idx_pand = muon_candidate_indices_pand[0];
        }

        if(in_fv_reco_pand && contained_fraction > CONTAINED_FRAC ){
            if(signal) fv_pand_tp+=weight;
            else fv_pand_fp+=weight;
            if(nslice==1 && topological_score > TOPO_SCORE_CUT && cosmic_impact_parameter > COSMIC_IP_CUT){
                if(signal) numu_pand_tp+=weight;
                else numu_pand_fp+=weight;
                if(n_mips_pand ==2){
                    if (signal) mipTracks_pand_tp+=weight;
                    else mipTracks_pand_fp+=weight;
                    if(has_muon_pand){
                        if(signal) muon_pand_tp+=weight;
                        else muon_pand_fp+=weight;
                        if(muon_energy_pass_pand){
                            if(signal) muon_energy_pand_tp+=weight;
                            else muon_energy_pand_fp+=weight;
                            if(muon_track_pass_pand){
                                if(signal) muon_track_pand_tp+=weight;
                                else muon_track_pand_fp+=weight;
                                presel_pand = true;
                            }
                            else if(signal) muon_track_pand_fn+=weight;
                        }
                        else if(signal) muon_energy_pand_fn+=weight;
                    }
                    else if(signal) muon_pand_fn+=weight;
                }
                else if(signal) mipTracks_pand_fn+=weight;
            }
            else if(signal) numu_pand_fn+=weight;
        }
        else if(signal) fv_pand_fn+=weight;

        bool has_pipm_pand = false;
        bool pipm_contained = false;
        bool pipm_energy_pass_pand = false;
        bool pipm_track_pass_pand = false;

        int current_lead_shower_idx = BOGUS_INDEX;
        int current_sublead_shower_idx = BOGUS_INDEX;

        if (presel_pand) {
            for(size_t i = 0; i < nReconstructedParticles; ++i){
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
                Int_t nuGr_score = nuGraph_score->at(i);

                if (planehits_u <= 0 || planehits_v <= 0 || planehits_y <= 0) continue; //skip unphysical values or not well reconstructed particles

                if (gen != 2) continue; //only look particles coming from the vertex to save time

                bool isContained = (trkEndx > FV_X_MIN && trkEndx < FV_X_MAX && trkEndy > FV_Y_MIN && trkEndy < FV_Y_MAX && trkEndz > FV_Z_MIN && trkEndz < FV_Z_MAX);

                //pion candidate
                if (gen == 2 && trk_score_val > TRACK_SCORE_CUT && mip_frac > CHARGED_PI_MIP_CUT && hip_frac < CHARGED_PI_HIP_CUT && i != muon_candidate_idx_pand ){
                    has_pipm_pand = true;
                    if (isContained){
                        pipm_contained = true;
                        float mom = std::sqrt(trkMomMuMCS*trkMomMuMCS + trkMomMuRange*trkMomMuRange)/2; //take average of MCS and range momentum as an estimate of true momentum, and apply cut to help separate from muons and misreconstructed tracks
                        if (mom > CHARGED_PI_MOM_CUT) {
                            pipm_energy_pass_pand = true;
                            if (trkLen >= PION_MIN_LENGTH_CUT && trkLen < PION_MAX_LENGTH_CUT){
                                pipm_track_pass_pand = true;
                                pion_candidate_idx_pand = i;
                                n_cpions_pand++;
                                output_cpi_E_pand = std::sqrt(mom*mom + PI_PLUS_MASS*PI_PLUS_MASS);
                                output_cpi_p_pand = mom;
                                pand_charged_pi_true_pdg.push_back(true_pdg);
                            }
                        }
                    }
                }

                //pi0 candidate
                
                if (shr_dedx_y->at(i) > NEUTRAL_PI_SHR_DEDX_CUT && nuGr_score == 2){ //&& trk_score_val < NEUTRAL_PI_SHOWER_SCORE_CUT ){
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
                    if (energy > NEUTRAL_PI_SHR2_ENERGY_CUT) { //apply energy cut to help separate from low energy showers
                        pand_photon_true_pdg.push_back(true_pdg);
                        n_photons_pand++;
                        if (current_lead_shower_idx == BOGUS_INDEX && energy > NEUTRAL_PI_SHR1_ENERGY_CUT) { //apply energy cut to help separate from low energy showers
                            current_lead_shower_idx = i;
                            E_shr1_pand = energy;
                        }
                        else if (current_sublead_shower_idx == BOGUS_INDEX) {
                            current_sublead_shower_idx = i;
                            E_shr2_pand = energy;
                        }
                        if(current_lead_shower_idx != BOGUS_INDEX && current_sublead_shower_idx != BOGUS_INDEX){
                            if (E_shr1_pand > E_shr2_pand) {
                                lead_shower_idx_pand = current_lead_shower_idx;
                                sublead_shower_idx_pand = current_sublead_shower_idx;
                            }
                            else {
                                lead_shower_idx_pand = current_sublead_shower_idx;
                                sublead_shower_idx_pand = current_lead_shower_idx;
                            }
                            n_npions_pand++;
                            output_npi_E_pand = E_shr1_pand + E_shr2_pand;
                            output_npi_p_pand = std::sqrt(output_npi_E_pand*output_npi_E_pand - PI_ZERO_MASS*PI_ZERO_MASS);
                            E_shr1_pand = 0;
                            E_shr2_pand = 0;
                            current_lead_shower_idx = BOGUS_INDEX;
                            current_sublead_shower_idx = BOGUS_INDEX;
                            
                        }
                    }
                }
            }
            
            
            //pi0 candidate if only one shower passes selection (to help with efficiency, since pi0 reconstruction is not very efficient and we don't want to lose too many signal events, but still want to apply some selection to help with purity)
            if (n_npions_pand == 0 && current_lead_shower_idx != BOGUS_INDEX){
                float energy = 0;
                if (shr_energy_u->at(current_lead_shower_idx) > 0){
                    energy += shr_energy_u->at(current_lead_shower_idx)*0.001; //convert from MeV to GeV
                }
                if (shr_energy_v->at(current_lead_shower_idx) > 0){
                    energy += shr_energy_v->at(current_lead_shower_idx)*0.001; //convert from MeV to GeV
                }
                if (shr_energy_y->at(current_lead_shower_idx) > 0){
                    energy += shr_energy_y->at(current_lead_shower_idx)*0.001; //convert from MeV to GeV
                }
                if (shr_dedx_y->at(current_lead_shower_idx)> NEUTRAL_PI_ONESHR_DEDX_CUT && energy > NEUTRAL_PI_ONESHR_ENERGY_CUT){
                    n_npions_pand = 1;
                    lead_shower_idx_pand = current_lead_shower_idx;
                    output_npi_E_pand = energy;
                    output_npi_p_pand = std::sqrt(energy*energy - PI_ZERO_MASS*PI_ZERO_MASS);
                }
            }
        }

        if(has_pipm_pand){
            if(signal) pipm_pand_tp+=weight;
            else if(!signal) pipm_pand_fp+=weight;
            if(pipm_contained) {
                if(signal) pipm_contained_pand_tp+=weight;
                else if(!signal) pipm_contained_pand_fp+=weight;
                if(pipm_energy_pass_pand){
                    if(signal) pipm_energy_pand_tp+=weight;
                    else if(!signal) pipm_energy_pand_fp+=weight;
                    if(pipm_track_pass_pand){
                        if(signal) pipm_track_pand_tp+=weight;
                        else if(!signal) pipm_track_pand_fp+=weight;
                        if(n_cpions_pand ==1){
                            if(signal) pipm_one_pand_tp+=weight;
                            else if(!signal) pipm_one_pand_fp+=weight;
                            if(n_npions_pand == 1){
                                if(signal) pi0_pand_tp+=weight;
                                else if(!signal) pi0_pand_fp+=weight;
                                pand_selected = true;
                                n_pand_selected+=weight;
                                output_pand_selected = 1;
                                if (true_muon) n_true_muons_pand+=weight;
                                if (true_cpi) n_true_cpis_pand+=weight;
                                if (true_npi) n_true_npis_pand+=weight;
                            }
                            else if(signal) pi0_pand_fn+=weight;
                        }
                        else if(signal) pipm_one_pand_fn+=weight;
                    }
                    else if(signal) pipm_track_pand_fn+=weight;
                }
                else if(signal) pipm_energy_pand_fn+=weight;
            }
            else if(signal) pipm_contained_pand_fn+=weight;
        }
        else if(signal) pipm_pand_fn+=weight;
        

        //create histograms for stacked plot
        if (pand_selected) {

            double p = output_cpi_p_pand;
            if (p>0){  //skip unphysical values

                if (signal)             pandCpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       pandCpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          pandCpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    pandCpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       pandCpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         pandCpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       pandCpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    pandCpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    pandCpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    pandCpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    pandCpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         pandCpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (pand_selected) {

            double p = output_npi_p_pand;
            if (p>0) { //skip unphysical values

                if (signal)             pandNpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       pandNpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          pandNpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    pandNpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       pandNpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         pandNpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       pandNpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    pandNpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    pandNpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    pandNpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    pandNpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         pandNpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (pand_selected) {

            double p = output_true_cpi_mom;
            if (p>0){  //skip unphysical values

                if (signal)             pandTrueCpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       pandTrueCpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          pandTrueCpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    pandTrueCpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       pandTrueCpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         pandTrueCpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       pandTrueCpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    pandTrueCpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    pandTrueCpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    pandTrueCpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    pandTrueCpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         pandTrueCpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (pand_selected) {

            double p = output_true_npi_mom;
            if (p>0) { //skip unphysical values

                if (signal)             pandTrueNpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       pandTrueNpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          pandTrueNpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    pandTrueNpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       pandTrueNpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         pandTrueNpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       pandTrueNpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    pandTrueNpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    pandTrueNpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    pandTrueNpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    pandTrueNpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         pandTrueNpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        //fill NuE histogram for pandora selected events
        if (pand_selected){
            if (nu_e > 0) { //skip unphysical values

                if (signal)             pandNuE["Signal"]->Fill(nu_e, weight);
                else if (unknown)       pandNuE["Unknown"]->Fill(nu_e, weight);
                else if (oofv)          pandNuE["OOFV"]->Fill(nu_e, weight);
                else if (nc1cpi1npi)    pandNuE["NC1#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (ncother)       pandNuE["NCOther"]->Fill(nu_e, weight);
                else if (ccnue)         pandNuE["CC#nu_{e}"]->Fill(nu_e, weight);
                else if (ccother)       pandNuE["CCOther"]->Fill(nu_e, weight);
                else if (cc2cpi1npi)    pandNuE["CC2#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi2npi)    pandNuE["CC1#pi^{+/-}2#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi0npi)    pandNuE["CC1#pi^{+/-}0#pi^{0}"]->Fill(nu_e, weight);
                else if (CC0cpi1npi)    pandNuE["CC0#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc0pi)         pandNuE["CC0#pi"]->Fill(nu_e, weight);
            }
        }
        

        //selection based on lantern
        
        // Identify muon and pion candidates
        Int_t muon_candidate_idx_lant = BOGUS_INDEX;
        Int_t pion_candidate_idx_lant = BOGUS_INDEX;
        Int_t lead_shower_idx_lant = BOGUS_INDEX;
        Int_t sublead_shower_idx_lant = BOGUS_INDEX;
        Int_t n_cpions_lant = 0;
        Int_t n_npions_lant = 0;
        Int_t n_muons_lant = 0;
        Int_t n_showers_lant = 0;
        Int_t n_mips_lant = 0;

        bool has_muon_lant = false;
        bool muon_energy_pass_lant = false;
        bool muon_track_pass_lant = false;

        //muon selection based on lantern
        std::vector<int> muon_candidate_indices_lant;
        std::vector<float> muon_scores_lant;

        bool lant_in_fv = (vtx_x > FV_X_MIN && vtx_x < FV_X_MAX &&
                            vtx_y > FV_Y_MIN && vtx_y < FV_Y_MAX &&
                            vtx_z > FV_Z_MIN && vtx_z < FV_Z_MAX);

        int n_contained_tracks = 0;

        size_t nTracks = lantern_ntrk;
        for (size_t j = 0; j < nTracks; ++j){
            bool isSecondary = lantern_trk_secondary[j];
            Float_t pi_score = exp(lantern_trk_pi_score[j]); //convert from log scale to linear scale for better interpretability, since the cut value is easier to understand in linear scale
            Float_t mu_score = exp(lantern_trk_mu_score[j]);
            Float_t p_score = exp(lantern_trk_p_score[j]);
            Float_t reco_energy = lantern_trk_reco_energy[j]*0.001; //convert from MeV to GeV 
            Float_t trkStartX = lantern_trk_startX[j];
            Float_t trkStartY = lantern_trk_startY[j];
            Float_t trkStartZ = lantern_trk_startZ[j];
            Float_t trkEndX = lantern_trk_endX[j];
            Float_t trkEndY = lantern_trk_endY[j];
            Float_t trkEndZ = lantern_trk_endZ[j];
            Float_t trkDistToVtx = lantern_distanceToVtx[j];

            Float_t true_pdg = std::abs(lantern_trk_true_pid[j]);

            Float_t total_E_mu = reco_energy + MUON_MASS; //add muon mass to reconstructed energy to get total energy

            Float_t trkLen = std::sqrt(std::pow(trkEndX - trkStartX, 2) + std::pow(trkEndY - trkStartY, 2) + std::pow(trkEndZ - trkStartZ, 2));
            Float_t muMom = std::sqrt(total_E_mu*total_E_mu - MUON_MASS*MUON_MASS); //use muon mass to calculate momentum

            if(mu_score > MUON_SCORE_CUT || pi_score > CHARGED_PI_SCORE_CUT) n_mips_lant++; //count number of mip-like tracks based on score

            bool isContained = (trkEndX > FV_X_MIN && trkEndX < FV_X_MAX && trkEndY > FV_Y_MIN && trkEndY < FV_Y_MAX && trkEndZ > FV_Z_MIN && trkEndZ < FV_Z_MAX);
            if (isContained) n_contained_tracks++;

            if (mu_score > MUON_SCORE_CUT && !isSecondary && trkDistToVtx < MUON_LANTERN_VTX_DISTANCE_CUT) {
                has_muon_lant = true;
                if(isContained &&reco_energy > MUON_E_RANGE_MIN_CUT && reco_energy < MUON_E_RANGE_MAX_CUT){
                    muon_energy_pass_lant = true;
                    if(trkLen >= MUON_LENGTH_CUT && trkLen < MUON_UNCONTAINED_LENGTH_CUT){
                        muon_track_pass_lant = true;
                        muon_candidate_indices_lant.push_back(j);
                        muon_scores_lant.push_back(mu_score);
                        n_muons_lant++;
                        output_mu_E_lant = reco_energy;
                        output_mu_p_lant = muMom;
                        lant_muon_true_pdg.push_back(true_pdg);
                    }
                }
                else if(!isContained && reco_energy > MUON_E_MCS_MIN_CUT){
                    muon_energy_pass_lant = true;
                    if(trkLen >= MUON_UNCONTAINED_LENGTH_CUT){
                        muon_track_pass_lant = true;
                        muon_candidate_indices_lant.push_back(j);
                        muon_scores_lant.push_back(mu_score);
                        n_muons_lant++;
                        output_mu_E_lant = reco_energy;
                        output_mu_p_lant = muMom;
                        lant_muon_true_pdg.push_back(true_pdg);
                    }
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
        if(lant_in_fv && n_contained_tracks >= 1 && vtxIsFiducial==1 ) {
            if(signal) fv_lant_tp+=weight;
            else fv_lant_fp+=weight;
            if(foundVertex==1 && vtx_score > VERTEX_SCORE_CUT && vtxFracHitsOnCosmic < COSMIC_FRAC_CUT) {
                if(signal) numu_lant_tp+=weight;
                else numu_lant_fp+=weight;
                if(n_mips_lant ==2){
                    if (signal) mipTracks_lant_tp+=weight;
                    else mipTracks_lant_fp+=weight;
                    if(has_muon_lant){
                        if(signal) muon_lant_tp+=weight;
                        else muon_lant_fp+=weight;
                        if(muon_energy_pass_lant){
                            if(signal) muon_energy_lant_tp+=weight;
                            else muon_energy_lant_fp+=weight;
                            if(muon_track_pass_lant){
                                if(signal) muon_track_lant_tp+=weight;
                                else muon_track_lant_fp+=weight;
                                presel_lant = true;
                            }
                            else if(signal) muon_track_lant_fn+=weight;
                        }
                        else if(signal) muon_energy_lant_fn+=weight;
                    }
                    else if(signal) muon_lant_fn+=weight;
                }
                else if(signal) mipTracks_lant_fn+=weight;
            }
            else if(signal) numu_lant_fn+=weight;
        }
        else if(signal) fv_lant_fn+=weight;

        bool has_pipm_lant = false;
        bool pipm_energy_lant = false;
        bool pipm_contained_lant = false;
        bool pipm_track_lant = false;

        if (presel_lant){
            //charged pion candidates
            for (size_t j = 0; j < nTracks; ++j){
                bool isSecondary = lantern_trk_secondary[j];
                Float_t pi_score = exp(lantern_trk_pi_score[j]); //convert from log scale to linear scale for better interpretability, since the cut value is easier to understand in linear scale
                Float_t mu_score = exp(lantern_trk_mu_score[j]);
                Float_t p_score = exp(lantern_trk_p_score[j]);
                Float_t reco_energy = lantern_trk_reco_energy[j]*0.001; //convert from MeV to GeV
                Float_t trkStartX = lantern_trk_startX[j];
                Float_t trkStartY = lantern_trk_startY[j];
                Float_t trkStartZ = lantern_trk_startZ[j];
                Float_t trkEndX = lantern_trk_endX[j];
                Float_t trkEndY = lantern_trk_endY[j];
                Float_t trkEndZ = lantern_trk_endZ[j];
                Float_t trkDistToVtx = lantern_distanceToVtx[j];

                Float_t true_pdg = std::abs(lantern_trk_true_pid[j]);

                Float_t total_E_pi = reco_energy + PI_PLUS_MASS; //add pion mass to reconstructed energy to get total energy 

                Float_t trkLen = std::sqrt(std::pow(trkEndX - trkStartX, 2) + std::pow(trkEndY - trkStartY, 2) + std::pow(trkEndZ - trkStartZ, 2));
                Float_t piMom = std::sqrt(total_E_pi*total_E_pi - PI_PLUS_MASS*PI_PLUS_MASS); //use pion mass to calculate momentum

                bool isContained = (trkEndX > FV_X_MIN && trkEndX < FV_X_MAX && trkEndY > FV_Y_MIN && trkEndY < FV_Y_MAX && trkEndZ > FV_Z_MIN && trkEndZ < FV_Z_MAX);

                if (!isSecondary && trkDistToVtx < MUON_LANTERN_VTX_DISTANCE_CUT && pi_score > CHARGED_PI_SCORE_CUT  && j != muon_candidate_idx_lant){
                    has_pipm_lant = true;
                    if (isContained) {
                        pipm_contained_lant = true;
                        if (piMom > CHARGED_PI_MOM_CUT) {
                            pipm_energy_lant = true;
                            if (trkLen >= PION_MIN_LENGTH_CUT && trkLen < PION_MAX_LENGTH_CUT){
                                pipm_track_lant = true;
                                pion_candidate_idx_lant = j;
                                n_cpions_lant++;
                                output_cpi_E_lant = reco_energy;
                                output_cpi_p_lant = piMom;
                                lant_charged_pi_true_pdg.push_back(true_pdg);
                            }
                        }
                    }
                }

            }
        }
        if (has_pipm_lant){
            if(signal) pipm_lant_tp += weight;
            else if (!signal) pipm_lant_fp += weight;
            if(pipm_contained_lant){
                if(signal) pipm_contained_lant_tp += weight;
                else if(!signal) pipm_contained_lant_fp += weight;
                if(pipm_energy_lant){
                    if (signal) pipm_energy_lant_tp += weight;
                    else if (!signal) pipm_energy_lant_fp += weight;
                    if(pipm_track_lant){
                        if(signal) pipm_track_lant_tp += weight;
                        else if(!signal) pipm_track_lant_fp += weight;
                        if (n_cpions_lant == 1) {
                            if (signal) pipm_one_lant_tp+=weight;
                            else if (!signal) pipm_one_lant_fp+=weight;

                            size_t nShowers = lantern_nshr;
                            Int_t current_leading_shower_idx = BOGUS_INDEX;
                            Int_t current_subleading_shower_idx = BOGUS_INDEX;
                            //pi0 candidate
                            for (size_t j = 0; j < nShowers; ++j){
                                bool isSecondary = lantern_shr_secondary[j];
                                Float_t phscore = exp(lantern_shr_phscore[j]); //convert from log scale to linear scale for better interpretability, since the cut value is easier to understand in linear scale
                                Float_t energy = lantern_shr_energy[j] / 1000.; //convert from MeV to GeV
                                Float_t true_pdg = std::abs(lantern_shr_true_pid[j]);
                                if (phscore > SHOWER_PHOTON_SCORE_CUT && !isSecondary){
                                    lant_photon_true_pdg.push_back(true_pdg);
    
                                    if (current_leading_shower_idx == BOGUS_INDEX || current_subleading_shower_idx == BOGUS_INDEX){
                                        if (energy > NEUTRAL_PI_SHR2_ENERGY_CUT){
                                            if (current_leading_shower_idx == BOGUS_INDEX  && energy > NEUTRAL_PI_SHR1_ENERGY_CUT){
                                                current_leading_shower_idx = j;
                                            }
                                            else if (current_subleading_shower_idx == BOGUS_INDEX){
                                                current_subleading_shower_idx = j;
                                            }
                                        }
                                    }  
                                }

                                if (current_leading_shower_idx != BOGUS_INDEX && current_subleading_shower_idx != BOGUS_INDEX){
                                    float E1 = lantern_shr_energy[current_leading_shower_idx] / 1000.; //convert from MeV to GeV
                                    float E2 = lantern_shr_energy[current_subleading_shower_idx] / 1000.; //convert from MeV to GeV
                    
                                    lead_shower_idx_lant = current_leading_shower_idx;
                                    sublead_shower_idx_lant = current_subleading_shower_idx;
                                    n_npions_lant++;
                                    current_leading_shower_idx = BOGUS_INDEX; //reset for next showers
                                    current_subleading_shower_idx = BOGUS_INDEX;
                                    output_npi_E_lant = E1 + E2;
                                    output_npi_p_lant = std::sqrt(output_npi_E_lant*output_npi_E_lant - PI_ZERO_MASS*PI_ZERO_MASS);
                                }
                            }

                            //pi0 candidate if only one shower passes selection (to help with efficiency, since pi0 reconstruction is not very efficient and we don't want to lose too many signal events, but still want to apply some selection to help with purity)
                            if (n_npions_lant == 0 && ((current_leading_shower_idx != BOGUS_INDEX && current_subleading_shower_idx == BOGUS_INDEX))){
                                float energy = lantern_shr_energy[current_leading_shower_idx] / 1000.; //convert from MeV to GeV
                                if (energy > NEUTRAL_PI_ONESHR_ENERGY_CUT){
                                    n_npions_lant = 1;
                                    output_npi_E_lant = energy;
                                    output_npi_p_lant = std::sqrt(energy*energy - PI_ZERO_MASS*PI_ZERO_MASS);
                                    lead_shower_idx_lant = (current_leading_shower_idx != BOGUS_INDEX) ? current_leading_shower_idx : current_subleading_shower_idx;
                                }
                            }

                            if(n_npions_lant == 1) {
                                if (signal) pi0_lant_tp+=weight;
                                else if (!signal) pi0_lant_fp+=weight;
                                lant_selected = true;
                                n_lant_selected+= weight;
                                output_lant_selected = 1;
                                if (true_muon) n_true_muons_lant+= weight;
                                if (true_cpi) n_true_cpis_lant+= weight;
                                if (true_npi) n_true_npis_lant+= weight;
                            }
                            else if (signal) pi0_lant_fn+=weight;

                        }
                        else if (signal) pipm_one_lant_fn+=weight;
                    }
                    else if(signal) pipm_track_lant_fn += weight;
                }
                else if(signal) pipm_energy_lant_fn += weight;
            }
            else if(signal) pipm_contained_lant_fn += weight;
        }
        else if(signal) pipm_lant_fn += weight;


        if (lant_selected) {
            double p = output_cpi_p_lant;
            if (p>0) { //skip unphysical values

                if (signal)             lantCpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       lantCpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          lantCpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    lantCpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       lantCpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         lantCpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       lantCpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    lantCpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    lantCpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    lantCpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    lantCpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         lantCpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (lant_selected) {
            double p = output_npi_p_lant;
            if (p>0) { //skip unphysical values

                if (signal)             lantNpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       lantNpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          lantNpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    lantNpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       lantNpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         lantNpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       lantNpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    lantNpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    lantNpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    lantNpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    lantNpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         lantNpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

               if (lant_selected) {
            double p = output_true_cpi_mom;
            if (p>0) { //skip unphysical values

                if (signal)             lantTrueCpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       lantTrueCpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          lantTrueCpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    lantTrueCpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       lantTrueCpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         lantTrueCpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       lantTrueCpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    lantTrueCpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    lantTrueCpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    lantTrueCpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    lantTrueCpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         lantTrueCpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (lant_selected) {
            double p = output_true_npi_mom;
            if (p>0) { //skip unphysical values

                if (signal)             lantTrueNpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       lantTrueNpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          lantTrueNpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    lantTrueNpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       lantTrueNpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         lantTrueNpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       lantTrueNpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    lantTrueNpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    lantTrueNpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    lantTrueNpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    lantTrueNpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         lantTrueNpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        //fill NuE histogram for lantern selected events
        if (lant_selected){
            if (nu_e > 0) { //skip unphysical values

                if (signal)             lantNuE["Signal"]->Fill(nu_e, weight);
                else if (unknown)       lantNuE["Unknown"]->Fill(nu_e, weight);
                else if (oofv)          lantNuE["OOFV"]->Fill(nu_e, weight);
                else if (nc1cpi1npi)    lantNuE["NC1cpi1npi"]->Fill(nu_e, weight);
                else if (ncother)       lantNuE["NCOther"]->Fill(nu_e, weight);
                else if (ccnue)         lantNuE["CC#nu_{e}"]->Fill(nu_e, weight);
                else if (ccother)       lantNuE["CCOther"]->Fill(nu_e, weight);
                else if (cc2cpi1npi)    lantNuE["CC2#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi2npi)    lantNuE["CC1#pi^{+/-}2#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi0npi)    lantNuE["CC1#pi^{+/-}0#pi^{0}"]->Fill(nu_e, weight);
                else if (CC0cpi1npi)    lantNuE["CC0#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc0pi)         lantNuE["CC0#pi"]->Fill(nu_e, weight);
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

        bool has_muon_wc = false;
        bool muon_energy_pass_wc = false;
        bool muon_track_pass_wc = false;

        //muon selection based on wirecell
        std::vector<int> muon_candidate_indices_wc;
        std::vector<float> muon_scores_wc;


        bool in_fv_wc = (reco_nuvtxX > FV_X_MIN && reco_nuvtxX < FV_X_MAX &&
                         reco_nuvtxY > FV_Y_MIN && reco_nuvtxY < FV_Y_MAX &&
                         reco_nuvtxZ > FV_Z_MIN && reco_nuvtxZ < FV_Z_MAX);

        bool gen_nu = (match_found == 1 && stm_eventtype != 0 && stm_lowenergy == 0 && stm_LM == 0 && stm_TGM == 0 && stm_STM == 0 && stm_FullDead == 0 && kine_nu_e > 0);

        bool other_presel = (bdt_numu_score > 0.9 && numu_cc_flag >= 0); //numu CC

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
            Int_t mother_id = reco_mother[j];

            Float_t distToVtx = std::sqrt(std::pow(start[0] - reco_nuvtxX, 2) + std::pow(start[1] - reco_nuvtxY, 2) + std::pow(start[2] - reco_nuvtxZ, 2));
            Float_t reco_energy = start_mom[3]; //in GeV
            Float_t trk_len = std::sqrt(std::pow(end[0] - start[0], 2) + std::pow(end[1] - start[1], 2) + std::pow(end[2] - start[2], 2));
            bool isContained = (end[0] > FV_X_MIN && end[0] < FV_X_MAX && end[1] > FV_Y_MIN && end[1] < FV_Y_MAX && end[2] > FV_Z_MIN && end[2] < FV_Z_MAX);
            Float_t mom = std::sqrt(end_mom[0]*end_mom[0] + end_mom[1]*end_mom[1] + end_mom[2]*end_mom[2]); //in GeV/c

            if (mother_id != 0) continue; //skip if not primary particle
            if (pdg == 2112 || pdg == 22) continue; //skip if "pseudo" particles

            if (pdg == MUON || pdg == PI_PLUS) n_mips_wc++; //count number of mip-like tracks based on score

            if (isContained) n_cont_wc++; //count number of contained particles

            if (distToVtx < MUON_LANTERN_VTX_DISTANCE_CUT && pdg == MUON){
                has_muon_wc = true;
                if (isContained && reco_energy < MUON_E_RANGE_MAX_CUT && reco_energy > MUON_E_RANGE_MIN_CUT) {
                    muon_energy_pass_wc = true;
                    if (trk_len >= MUON_LENGTH_CUT && trk_len < MUON_UNCONTAINED_LENGTH_CUT) {
                        muon_track_pass_wc = true;
                        muon_candidate_indices_wc.push_back(j);
                        muon_scores_wc.push_back(trk_len); //use track length as score for muon candidate selection, since longer tracks are more likely to be muons
                        n_muons_wc++;
                        output_mu_E_wc = reco_energy;
                        output_mu_p_wc = mom;
                
                        wc_muon_true_pdg.push_back(true_pdg);
                    }
                }
                if (!isContained && reco_energy > MUON_E_MCS_MIN_CUT) {
                    muon_energy_pass_wc = true;
                    if (trk_len >= MUON_UNCONTAINED_LENGTH_CUT) {
                        muon_track_pass_wc = true;
                        muon_candidate_indices_wc.push_back(j);
                        muon_scores_wc.push_back(trk_len); //use track length as score for muon candidate selection, since longer tracks are more likely to be muons
                        n_muons_wc++;
                        output_mu_E_wc = reco_energy;
                        output_mu_p_wc = mom;
                
                        wc_muon_true_pdg.push_back(true_pdg);
                    }
                }
                
                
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

        if(in_fv_wc && n_cont_wc >=1){
            if(signal) fv_wc_tp+=weight;
            else if(!signal) fv_wc_fp+=weight;
            if(other_presel){
                if(signal) numu_wc_tp+=weight;
                else if(!signal) numu_wc_fp+=weight;
                if(n_mips_wc == 2){
                    if(signal) mipTracks_wc_tp+=weight;
                    else if(!signal) mipTracks_wc_fp+=weight;
                    if(has_muon_wc){
                        if(signal) muon_wc_tp+=weight;
                        else if(!signal) muon_wc_fp+=weight;
                        if(muon_energy_pass_wc){
                            if(signal) muon_energy_wc_tp+=weight;
                            else if(!signal) muon_energy_wc_fp+=weight;
                            if(muon_track_pass_wc){
                                if(signal) muon_track_wc_tp+=weight;
                                else if(!signal) muon_track_wc_fp+=weight;
                                presel_wc = true;
                            }
                            else if(signal) muon_track_wc_fn+=weight;
                        }
                        else if(signal) muon_energy_wc_fn+=weight;
                    }
                    else if(signal) muon_wc_fn+=weight;
                }
                else if(signal) mipTracks_wc_fn+=weight;
            }
            else if(signal) numu_wc_fn+=weight;
        }
        else if(signal) fv_wc_fn+=weight;

        bool has_pipm_wc = false;
        bool pipm_contained_wc = false;
        bool pipm_energy_wc = false;
        bool pipm_track_wc = false;
       
        //pion candidate selection if passes preselection
        if (presel_wc){
            for (size_t j = 0; j < n_particles_wc; ++j){
                if (j == muon_candidate_idx_wc) continue; //skip if selected muon candidate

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
                Float_t mother_id = reco_mother[j];

                Float_t distToVtx = std::sqrt(std::pow(start[0] - reco_nuvtxX, 2) + std::pow(start[1] - reco_nuvtxY, 2) + std::pow(start[2] - reco_nuvtxZ, 2));
                Float_t reco_energy = start_mom[3]; //in GeV
                Float_t trk_len = std::sqrt(std::pow(end[0] - start[0], 2) + std::pow(end[1] - start[1], 2) + std::pow(end[2] - start[2], 2));
                bool isContained = (end[0] > FV_X_MIN && end[0] < FV_X_MAX && end[1] > FV_Y_MIN && end[1] < FV_Y_MAX && end[2] > FV_Z_MIN && end[2] < FV_Z_MAX);
                Float_t mom = std::sqrt(start_mom[0]*start_mom[0] + start_mom[1]*start_mom[1] + start_mom[2]*start_mom[2]); //in GeV/c

                if (mother_id != 0) continue; //skip if not primary particle
                if (pdg == 2112 || pdg == 22) continue; //skip if "pseudo" particles

                if(distToVtx < MUON_LANTERN_VTX_DISTANCE_CUT && (pdg == PI_PLUS || pdg == MUON)){
                    has_pipm_wc = true;
                    if(isContained){
                        pipm_contained_wc = true;
                        if(mom > CHARGED_PI_MOM_CUT){
                            pipm_energy_wc = true;
                            if(trk_len >= PION_MIN_LENGTH_CUT && trk_len < PION_MAX_LENGTH_CUT){
                                pipm_track_wc = true;
                                n_cpions_wc++;
                                pion_candidate_idx_wc = j;
                                output_cpi_E_wc = reco_energy;
                                output_cpi_p_wc = mom;
                                wc_charged_pi_true_pdg.push_back(true_pdg);
                            }
                        }
                    }
                }
            }

            if (has_pipm_wc){
                if(signal) pipm_wc_tp += weight;
                else if(!signal) pipm_wc_fp += weight;
                if(pipm_contained_wc){
                    if(signal) pipm_contained_wc_tp += weight;
                    else if(!signal) pipm_contained_wc_fp += weight;
                    if(pipm_energy_wc){
                        if(signal) pipm_energy_wc_tp += weight;
                        else if(!signal) pipm_energy_wc_fp += weight;
                        if(pipm_track_wc){
                            if (signal) pipm_track_wc_tp += weight;
                            else if(!signal) pipm_track_wc_fp += weight;
                            if (n_cpions_wc == 1) {
                                if (signal) pipm_one_wc_tp+=weight;
                                else if (!signal) pipm_one_wc_fp+=weight;
                                if(kine_pi0_flag == 1 && kine_pi0_e1 > NEUTRAL_PI_SHR1_ENERGY_CUT && kine_pi0_e2 > NEUTRAL_PI_SHR2_ENERGY_CUT){
                                    if (signal) pi0_wc_tp+=weight;
                                    else if (!signal) pi0_wc_fp+=weight;
                                    if(kine_pi0_mass * 0.001 > NEUTRAL_PI_INVARM_MIN_CUT && kine_pi0_mass *0.001 < NEUTRAL_PI_INVARM_MAX_CUT){
                                        if (signal) pi0_mass_wc_tp+=weight;
                                        else if (!signal) pi0_mass_wc_fp+=weight;
                                        if(kine_pi0_openangle < SHOWER_OPEN_ANGLE_CUT && kine_pi0_openangle > 0){
                                            if (signal) pi0_openangle_wc_tp+=weight;
                                            else if (!signal) pi0_openangle_wc_fp+=weight;
                                            if(kine_pi0_conv1_dist < NEUTRAL_PI_CONV_DIST_CUT_1 && kine_pi0_conv2_dist < NEUTRAL_PI_CONV_DIST_CUT_2){
                                                if (signal) pi0_conv_dist_wc_tp+=weight;
                                                else if (!signal) pi0_conv_dist_wc_fp+=weight;
                                                output_npi_E_wc = (kine_pi0_e1 + kine_pi0_e2) * 0.001; //convert from MeV to GeV
                                                output_npi_p_wc = std::sqrt(output_npi_E_wc*output_npi_E_wc - PI_ZERO_MASS*PI_ZERO_MASS);
                                                wc_selected = true;
                                                n_wc_selected+= weight;
                                                output_wc_selected = 1;
                                                if (true_muon) n_true_muons_wc+= weight;
                                                if (true_cpi) n_true_cpis_wc+= weight;
                                                if (true_npi) n_true_npis_wc+= weight;
                                            }
                                            else if (signal) pi0_conv_dist_wc_fn+=weight;
                                        }
                                        else if (signal) pi0_openangle_wc_fn+=weight;
                                    }
                                    else if (signal) pi0_mass_wc_fn+=weight;
                                }
                                else if (signal) pi0_wc_fn+=weight;
                            }
                            else if (signal) pipm_one_wc_fn+=weight;
                        }
                        else if(signal) pipm_track_wc_fn += weight;
                    }
                    else if(signal) pipm_energy_wc_fn += weight;
                }
                else if(signal) pipm_contained_wc_fn += weight;
            }
            else if (signal) pipm_wc_fn += weight;
        }


        if (wc_selected) {
            double p = output_cpi_p_wc;
            if (p>0) { //skip unphysical values

                if (signal)             WCCpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       WCCpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          WCCpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    WCCpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       WCCpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         WCCpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       WCCpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    WCCpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    WCCpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    WCCpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    WCCpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         WCCpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (wc_selected) {
            double p = output_npi_p_wc;
            if (p>0) { //skip unphysical values

                if (signal)             WCNpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       WCNpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          WCNpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    WCNpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       WCNpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         WCNpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       WCNpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    WCNpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    WCNpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    WCNpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         WCNpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (wc_selected) {
            double p = output_true_cpi_mom;
            if (p>0) { //skip unphysical values

                if (signal)             WCTrueCpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       WCTrueCpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          WCTrueCpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    WCTrueCpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       WCTrueCpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         WCTrueCpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       WCTrueCpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    WCTrueCpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    WCTrueCpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    WCTrueCpiMom["CC1#pi^{+/-}0#pi^{0}"]->Fill(p, weight);
                else if (CC0cpi1npi)    WCTrueCpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         WCTrueCpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        if (wc_selected) {
            double p = output_true_npi_mom;
            if (p>0) { //skip unphysical values

                if (signal)             WCTrueNpiMom["Signal"]->Fill(p, weight);
                else if (unknown)       WCTrueNpiMom["Unknown"]->Fill(p, weight);
                else if (oofv)          WCTrueNpiMom["OOFV"]->Fill(p, weight);
                else if (nc1cpi1npi)    WCTrueNpiMom["NC1#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (ncother)       WCTrueNpiMom["NCOther"]->Fill(p, weight);
                else if (ccnue)         WCTrueNpiMom["CC#nu_{e}"]->Fill(p, weight);
                else if (ccother)       WCTrueNpiMom["CCOther"]->Fill(p, weight);
                else if (cc2cpi1npi)    WCTrueNpiMom["CC2#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi2npi)    WCTrueNpiMom["CC1#pi^{+/-}2#pi^{0}"]->Fill(p, weight);
                else if (cc1cpi0npi)    WCTrueNpiMom["CC0#pi^{+/-}1#pi^{0}"]->Fill(p, weight);
                else if (cc0pi)         WCTrueNpiMom["CC0#pi"]->Fill(p, weight);
            }
        }

        //fill NuE histogram for lantern selected events
        if (wc_selected){
            if (nu_e > 0) { //skip unphysical values

                if (signal)             WCNuE["Signal"]->Fill(nu_e, weight);
                else if (unknown)       WCNuE["Unknown"]->Fill(nu_e, weight);
                else if (oofv)          WCNuE["OOFV"]->Fill(nu_e, weight);
                else if (nc1cpi1npi)    WCNuE["NC1cpi1npi"]->Fill(nu_e, weight);
                else if (ncother)       WCNuE["NCOther"]->Fill(nu_e, weight);
                else if (ccnue)         WCNuE["CC#nu_{e}"]->Fill(nu_e, weight);
                else if (ccother)       WCNuE["CCOther"]->Fill(nu_e, weight);
                else if (cc2cpi1npi)    WCNuE["CC2#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi2npi)    WCNuE["CC1#pi^{+/-}2#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi0npi)    WCNuE["CC1#pi^{+/-}0#pi^{0}"]->Fill(nu_e, weight);
                else if (CC0cpi1npi)    WCNuE["CC0#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc0pi)         WCNuE["CC0#pi"]->Fill(nu_e, weight);
            }
        }

       

        //final selection based on either Pandora, Lantern or WC
        if (lant_selected || pand_selected || wc_selected){
            either_selected = true;
            either_selected_count+= weight;
            output_either_selected = 1;
            if (true_muon) n_true_muons_either+= weight;
            if (true_cpi) n_true_cpis_either+= weight;
            if (true_npi) n_true_npis_either+= weight;
            if(signal) either_tp+= weight;
            else if(!signal) either_fp+= weight;
        }
        else if (!either_selected && signal){
            either_fn+= weight;
        }

        //fill NuE histogram for either selected events
        if (either_selected){
            if (nu_e > 0) { //skip unphysical values

                if (signal)             eitherNuE["Signal"]->Fill(nu_e, weight);
                else if (unknown)       eitherNuE["Unknown"]->Fill(nu_e, weight);
                else if (oofv)          eitherNuE["OOFV"]->Fill(nu_e, weight);
                else if (nc1cpi1npi)    eitherNuE["NC1#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (ncother)       eitherNuE["NCOther"]->Fill(nu_e, weight);
                else if (ccnue)         eitherNuE["CC#nu_{e}"]->Fill(nu_e, weight);
                else if (ccother)       eitherNuE["CCOther"]->Fill(nu_e, weight);
                else if (cc2cpi1npi)    eitherNuE["CC2#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi2npi)    eitherNuE["CC1#pi^{+/-}2#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi0npi)    eitherNuE["CC1#pi^{+/-}0#pi^{0}"]->Fill(nu_e, weight);
                else if (CC0cpi1npi)    eitherNuE["CC0#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc0pi)         eitherNuE["CC0#pi"]->Fill(nu_e, weight);
            }
        }

    }

    //calculate efficiency and purity for pandora selection
    std::vector<std::string> pandora_cuts = {"Fiducial", "#nu_{#mu} CC", "2 MIP", "#mu Candidate", "E_{mu} Cut",
                                                "l_{#mu} Cut", "#pi^{+/-} Candidate", "#pi^{+/-} Contained",
                                                "p_{#pi^{+/-}} Cut", "l_{#pi^{+/-}} Cut", "1 #pi^{+/-}", "#pi^{0} Candidate"};

    std::vector<double> pandora_efficiencies = {static_cast<double>(fv_pand_tp) / (n_signal), static_cast<double>(numu_pand_tp) / (n_signal),
                                                static_cast<double>(mipTracks_pand_tp) / (n_signal), static_cast<double>(muon_pand_tp) / (n_signal),
                                                static_cast<double>(muon_energy_pand_tp) / (n_signal), static_cast<double>(muon_track_pand_tp) / (n_signal),
                                                static_cast<double>(pipm_pand_tp) / (n_signal), static_cast<double>(pipm_contained_pand_tp) / (n_signal),
                                                static_cast<double>(pipm_energy_pand_tp) / (n_signal), static_cast<double>(pipm_track_pand_tp) / (n_signal),
                                                static_cast<double>(pipm_one_pand_tp) / (n_signal), static_cast<double>(pi0_pand_tp) / (n_signal)};

    std::vector<double> pandora_purities = {static_cast<double>(fv_pand_tp) / (fv_pand_tp + fv_pand_fp), static_cast<double>(numu_pand_tp) / (numu_pand_tp + numu_pand_fp),
                                                static_cast<double>(mipTracks_pand_tp) / (mipTracks_pand_tp + mipTracks_pand_fp), static_cast<double>(muon_pand_tp) / (muon_pand_tp + muon_pand_fp),
                                                static_cast<double>(muon_energy_pand_tp) / (muon_energy_pand_tp + muon_energy_pand_fp), static_cast<double>(muon_track_pand_tp) / (muon_track_pand_tp + muon_track_pand_fp),
                                                static_cast<double>(pipm_pand_tp) / (pipm_pand_tp + pipm_pand_fp), static_cast<double>(pipm_contained_pand_tp) / (pipm_contained_pand_tp + pipm_contained_pand_fp),
                                                static_cast<double>(pipm_energy_pand_tp) / (pipm_energy_pand_tp + pipm_energy_pand_fp), static_cast<double>(pipm_track_pand_tp) / (pipm_track_pand_tp + pipm_track_pand_fp),
                                                static_cast<double>(pipm_one_pand_tp) / (pipm_one_pand_tp + pipm_one_pand_fp), static_cast<double>(pi0_pand_tp) / (pi0_pand_tp + pi0_pand_fp)};


    //calculate efficiency and purity for lantern selection
    std::vector<std::string> lantern_cuts = {"Fiducial", "#nu_{#mu} CC", "2 MIP", "#mu Candidate", "E_{mu} Cut",
                                                "l_{#mu} Cut", "#pi^{+/-} Candidate", "#pi^{+/-} Contained",
                                                "p_{#pi^{+/-}} Cut", "l_{#pi^{+/-}} Cut", "1 #pi^{+/-}", "#pi^{0} Candidate"};
                                                
    std::vector<double> lantern_efficiencies = {static_cast<double>(fv_lant_tp) / (n_signal), static_cast<double>(numu_lant_tp) / (n_signal),
                                                static_cast<double>(mipTracks_lant_tp) / (n_signal), static_cast<double>(muon_lant_tp) / (n_signal),
                                                static_cast<double>(muon_energy_lant_tp) / (n_signal), static_cast<double>(muon_track_lant_tp) / (n_signal),
                                                static_cast<double>(pipm_lant_tp) / (n_signal), static_cast<double>(pipm_contained_lant_tp) / (n_signal),
                                                static_cast<double>(pipm_energy_lant_tp) / (n_signal), static_cast<double>(pipm_track_lant_tp) / (n_signal),
                                                static_cast<double>(pipm_one_lant_tp) / (n_signal), static_cast<double>(pi0_lant_tp) / (n_signal)};

    std::vector<double> lantern_purities = {static_cast<double>(fv_lant_tp) / (fv_lant_tp + fv_lant_fp), static_cast<double>(numu_lant_tp) / (numu_lant_tp + numu_lant_fp),
                                                static_cast<double>(mipTracks_lant_tp) / (mipTracks_lant_tp + mipTracks_lant_fp), static_cast<double>(muon_lant_tp) / (muon_lant_tp + muon_lant_fp),
                                                static_cast<double>(muon_energy_lant_tp) / (muon_energy_lant_tp + muon_energy_lant_fp), static_cast<double>(muon_track_lant_tp) / (muon_track_lant_tp + muon_track_lant_fp),
                                                static_cast<double>(pipm_lant_tp) / (pipm_lant_tp + pipm_lant_fp), static_cast<double>(pipm_contained_lant_tp) / (pipm_contained_lant_tp + pipm_contained_lant_fp),
                                                static_cast<double>(pipm_energy_lant_tp) / (pipm_energy_lant_tp + pipm_energy_lant_fp), static_cast<double>(pipm_track_lant_tp) / (pipm_track_lant_tp + pipm_track_lant_fp),
                                                static_cast<double>(pipm_one_lant_tp) / (pipm_one_lant_tp + pipm_one_lant_fp), static_cast<double>(pi0_lant_tp) / (pi0_lant_tp + pi0_lant_fp)};

    //calculate efficiency and purity for wirecell selection
    std::vector<std::string> wirecell_cuts = {"Fiducial", "#nu_{#mu} CC", "2 MIP", "#mu Candidate", "E_{mu} Cut",
                                                "l_{#mu} Cut", "#pi^{+/-} Candidate", "#pi^{+/-} Contained",
                                                "p_{#pi^{+/-}} Cut", "l_{#pi^{+/-}} Cut", "1 #pi^{+/-}", "#pi^{0} Candidate",
                                                "m_{#gamma} Cut", "#theta_{#gamma} Cut", "d_{#gamma} Cut"};
                                                
    std::vector<double> wirecell_efficiencies = {static_cast<double>(fv_wc_tp) / (n_signal), static_cast<double>(numu_wc_tp) / (n_signal),
                                                static_cast<double>(mipTracks_wc_tp) / (n_signal), static_cast<double>(muon_wc_tp) / (n_signal),
                                                static_cast<double>(muon_energy_wc_tp) / (n_signal), static_cast<double>(muon_track_wc_tp) / (n_signal),
                                                static_cast<double>(pipm_wc_tp) / (n_signal), static_cast<double>(pipm_contained_wc_tp) / (n_signal),
                                                static_cast<double>(pipm_energy_wc_tp) / (n_signal), static_cast<double>(pipm_track_wc_tp) / (n_signal),
                                                static_cast<double>(pipm_one_wc_tp) / (n_signal), static_cast<double>(pi0_wc_tp) / (n_signal),
                                                static_cast<double>(pi0_mass_wc_tp) / (n_signal), static_cast<double>(pi0_openangle_wc_tp) / (n_signal),
                                                static_cast<double>(pi0_conv_dist_wc_tp) / (n_signal)};

    std::vector<double> wirecell_purities = {static_cast<double>(fv_wc_tp) / (fv_wc_tp + fv_wc_fp), static_cast<double>(numu_wc_tp) / (numu_wc_tp + numu_wc_fp),
                                                static_cast<double>(mipTracks_wc_tp) / (mipTracks_wc_tp + mipTracks_wc_fp), static_cast<double>(muon_wc_tp) / (muon_wc_tp + muon_wc_fp),
                                                static_cast<double>(muon_energy_wc_tp) / (muon_energy_wc_tp + muon_energy_wc_fp), static_cast<double>(muon_track_wc_tp) / (muon_track_wc_tp + muon_track_wc_fp),
                                                static_cast<double>(pipm_wc_tp) / (pipm_wc_tp + pipm_wc_fp), static_cast<double>(pipm_contained_wc_tp) / (pipm_contained_wc_tp + pipm_contained_wc_fp),
                                                static_cast<double>(pipm_energy_wc_tp) / (pipm_energy_wc_tp + pipm_energy_wc_fp), static_cast<double>(pipm_track_wc_tp) / (pipm_track_wc_tp + pipm_track_wc_fp),
                                                static_cast<double>(pipm_one_wc_tp) / (pipm_one_wc_tp + pipm_one_wc_fp), static_cast<double>(pi0_wc_tp) / (pi0_wc_tp + pi0_wc_fp),
                                                static_cast<double>(pi0_mass_wc_tp) / (pi0_mass_wc_tp + pi0_mass_wc_fp), static_cast<double>(pi0_openangle_wc_tp) / (pi0_openangle_wc_tp + pi0_openangle_wc_fp),
                                                static_cast<double>(pi0_conv_dist_wc_tp) / (pi0_conv_dist_wc_tp + pi0_conv_dist_wc_fp)};

    //calculate efficiency and purity for either selection
    double either_selected_efficiency = static_cast<double>(either_tp) / (either_tp + either_fn);
    double either_selected_purity = static_cast<double>(either_tp) / (either_tp + either_fp);


    //pid purity and efficiency calculations
    double pand_muon_purity = static_cast<double>(n_true_muons_pand) / (pi0_pand_tp + pi0_pand_fp);
    double pand_cpion_purity = static_cast<double>(n_true_cpis_pand) / (pi0_pand_tp + pi0_pand_fp);
    double pand_npion_purity = static_cast<double>(n_true_npis_pand) / (pi0_pand_tp + pi0_pand_fp);
    double lant_muon_purity = static_cast<double>(n_true_muons_lant) / (pi0_lant_tp + pi0_lant_fp);
    double lant_cpion_purity = static_cast<double>(n_true_cpis_lant) / (pi0_lant_tp + pi0_lant_fp);
    double lant_npion_purity = static_cast<double>(n_true_npis_lant) / (pi0_lant_tp + pi0_lant_fp);
    double wc_muon_purity = static_cast<double>(n_true_muons_wc) / (pi0_conv_dist_wc_tp + pi0_conv_dist_wc_fp);
    double wc_cpion_purity = static_cast<double>(n_true_cpis_wc) / (pi0_conv_dist_wc_tp + pi0_conv_dist_wc_fp);
    double wc_npion_purity = static_cast<double>(n_true_npis_wc) / (pi0_conv_dist_wc_tp + pi0_conv_dist_wc_fp);
    double either_muon_purity = static_cast<double>(n_true_muons_either) / (either_selected_count);
    double either_cpion_purity = static_cast<double>(n_true_cpis_either) / (either_selected_count);
    double either_npion_purity = static_cast<double>(n_true_npis_either) / (either_selected_count);

    double pot_scale = full_pot / pot;
    double scaled_signal = n_signal * pot_scale;
    double scaled_pand_selected = (pi0_pand_tp + pi0_pand_fp) * pot_scale;
    double scaled_lant_selected = (pi0_lant_tp + pi0_lant_fp) * pot_scale;
    double scaled_wc_selected = (pi0_conv_dist_wc_tp + pi0_conv_dist_wc_fp) * pot_scale;
    double scaled_either_selected = either_selected_count * pot_scale;

    //print results
    std::cout << "Number of signal events: " << n_signal << std::endl;
    std::cout << "Number of selected pandora events: " << pi0_pand_tp + pi0_pand_fp << std::endl;
    std::cout << "Number of selected Lantern events: " << pi0_lant_tp + pi0_lant_fp << std::endl;
    std::cout << "Number of selected wirecell events: " << pi0_conv_dist_wc_tp + pi0_conv_dist_wc_fp << std::endl;
    std::cout << "Number of selected either events: " << either_selected_count << std::endl;

    std::cout << "Scaled number of signal events (to full POT): " << scaled_signal << std::endl;
    std::cout << "Scaled number of selected pandora events (to full POT): " << scaled_pand_selected << std::endl;
    std::cout << "Scaled number of selected Lantern events (to full POT): " << scaled_lant_selected << std::endl;
    std::cout << "Scaled number of selected wirecell events (to full POT): " << scaled_wc_selected << std::endl;
    std::cout << "Scaled number of selected either events (to full POT): " << scaled_either_selected << std::endl;

    std::cout << "Pandora efficiency: " << pandora_efficiencies[pandora_efficiencies.size()-1] << std::endl;
    std::cout << "Pandora purity: " << pandora_purities[pandora_purities.size()-1] << std::endl;
    std::cout << "LANTERN efficiency: " << lantern_efficiencies[lantern_efficiencies.size()-1] << std::endl;
    std::cout << "LANTERN purity: " << lantern_purities[lantern_purities.size()-1] << std::endl;
    std::cout << "Wire-Cell efficiency: " << wirecell_efficiencies[wirecell_efficiencies.size()-1] << std::endl;
    std::cout << "Wire-Cell purity: " << wirecell_purities[wirecell_purities.size()-1] << std::endl;
    std::cout << "Combined efficiency: " << either_selected_efficiency << std::endl;
    std::cout << "Combined purity: " << either_selected_purity << std::endl;

    
    std::cout << "Pandora Muon Purity: " << pand_muon_purity << std::endl;
    std::cout << "Lantern Muon Purity: " << lant_muon_purity << std::endl;
    std::cout << "Wirecell Muon Purity: " << wc_muon_purity << std::endl;
    std::cout << "Either Muon Purity: " << either_muon_purity << std::endl;


    std::cout << "Pandora Charged Pion Purity: " << pand_cpion_purity << std::endl;
    std::cout << "Lantern Charged Pion Purity: " << lant_cpion_purity << std::endl;
    std::cout << "Wirecell Charged Pion Purity: " << wc_cpion_purity << std::endl;
    std::cout << "Either Charged Pion Purity: " << either_cpion_purity << std::endl;


    std::cout << "Pandora Neutral Pion Purity: " << pand_npion_purity << std::endl;
    std::cout << "Lantern Neutral Pion Purity: " << lant_npion_purity << std::endl;
    std::cout << "Wirecell Neutral Pion Purity: " << wc_npion_purity << std::endl;
    std::cout << "Either Neutral Pion Purity: " << either_npion_purity << std::endl;

    for(int i = 0; i < pandora_cuts.size(); i++){
        std::cout << "Pandora Cut: " << pandora_cuts[i] << ", Efficiency: " << pandora_efficiencies[i] << ", Purity: " << pandora_purities[i] << std::endl;
    }
    for(int i = 0; i < lantern_cuts.size(); i++){
        std::cout << "Lantern Cut: " << lantern_cuts[i] << ", Efficiency: " << lantern_efficiencies[i] << ", Purity: " << lantern_purities[i] << std::endl;
    }
    for(int i = 0; i < wirecell_cuts.size(); i++){
        std::cout << "Wirecell Cut: " << wirecell_cuts[i] << ", Efficiency: " << wirecell_efficiencies[i] << ", Purity: " << wirecell_purities[i] << std::endl;
    }

    
    //draw efficiency and purity graphs
    draw_efficiency(pandora_efficiencies, pandora_purities, pandora_cuts, "Pandora Efficiency and Purity", "outputs/pandora_efficiency_purity.png");
    draw_efficiency(lantern_efficiencies, lantern_purities, lantern_cuts, "Lantern Efficiency and Purity", "outputs/lantern_efficiency_purity.png");
    draw_efficiency(wirecell_efficiencies, wirecell_purities, wirecell_cuts, "Wirecell Efficiency and Purity", "outputs/wirecell_efficiency_purity.png");

    //draw stacked histogram
    draw_stacked_hist(pandCpiMom, "Pandora Selected Events", "Reconstructed Pi+/- Momentum [GeV/c]", "outputs/cut_pandora_cpi.png");
    draw_stacked_hist(lantCpiMom, "LANTERN Selected Events", "Reconstructed Pi+/- Momentum [GeV/c]", "outputs/cut_lantern_cpi.png");
    draw_stacked_hist(WCCpiMom, "Wire-Cell Selected Events", "Recounstructed Pi+/- Momentum [GeV/c]", "outputs/cut_wirecell_cpi.png");
    draw_stacked_hist(pandNpiMom, "Pandora Selected Events", "Reconstructed Pi0 Momentum [GeV/c]", "outputs/cut_pandora_npi.png");
    draw_stacked_hist(lantNpiMom, "LANTERN Selected Events", "Reconstructed Pi0 Momentum [GeV/c]", "outputs/cut_lantern_npi.png");
    draw_stacked_hist(WCNpiMom, "Wire-Cell Selected Events", "Reconstructed Pi0 Momentum [GeV/c]", "outputs/cut_wirecell_npi.png");
    draw_stacked_hist(pandNuE, "Pandora Selected Events", "Neutrino Energy [GeV]", "outputs/cut_pandora_nuE.png");
    draw_stacked_hist(lantNuE, "LANTERN Selected Events", "Neutrino Energy [GeV]", "outputs/cut_lantern_nuE.png");
    draw_stacked_hist(WCNuE, "Wire-Cell Selected Events", "Neutrino Energy [GeV]", "outputs/cut_wirecell_nuE.png");
    draw_stacked_hist(eitherNuE, "Either Pandora or Lantern Selected Events", "Neutrino Energy [GeV]", "outputs/cut_either_nuE.png");
    draw_stacked_hist(trueNuE, "True Neutrino Energy", "Neutrino Energy [GeV]", "outputs/true_nuE.png");
    draw_stacked_hist(pandTrueCpiMom, "Pandora Selected Events", "True Pi+/- Momentum [GeV/c]", "outputs/cut_pandora_true_cpi.png");
    draw_stacked_hist(lantTrueCpiMom, "LANTERN Selected Events", "True Pi+/- Momentum [GeV/c]", "outputs/cut_lantern_true_cpi.png");
    draw_stacked_hist(WCTrueCpiMom, "Wire-Cell Selected Events", "True Pi+/- Momentum [GeV/c]", "outputs/cut_wirecell_true_cpi.png");
    draw_stacked_hist(pandTrueNpiMom, "Pandora Selected Events", "True Pi0 Momentum [GeV/c]", "outputs/cut_pandora_true_npi.png");
    draw_stacked_hist(lantTrueNpiMom, "LANTERN Selected Events", "True Pi0 Momentum [GeV/c]", "outputs/cut_lantern_true_npi.png");
    draw_stacked_hist(WCTrueNpiMom, "Wire-Cell Selected Events", "True Pi0 Momentum [GeV/c]", "outputs/cut_wirecell_true_npi.png");

    //save output tree
    outputTree->Write();

    //clean up
    inputFile->Close();
    outputFile->Close();

}