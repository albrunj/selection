/*********************************
*
* numuCC1cpi1npi.C
*
* Author: Albrun Johnson
* Email: albrjohn@iu.edu
*
* Created: Feb 04 2025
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


void draw_efficiency(double presel_eff, double presel_pur, double cut1_eff, double cut1_pur, double cut2_eff, double cut2_pur, const char* title, const char* outputFileName){

    //prepare data for graph
    std::vector<double> x = {1.0, 2.0, 3.0}; //x values for preselection, cut1, and cut2
    std::vector<double> efficiencies = {presel_eff, cut1_eff, cut2_eff};
    std::vector<double> purities     = {presel_pur, cut1_pur, cut2_pur};

    // Create canvas
    TCanvas* canvas = new TCanvas("canvas", "Efficiency vs Purity", 800, 600);

    // Create graph
    TGraph* graph_e = new TGraph(x.size(), x.data(), efficiencies.data());
    graph_e->SetMarkerStyle(21);
    graph_e->SetMarkerSize(1.5);
    graph_e->SetLineWidth(2);
    graph_e->SetLineColor(kBlue);
    graph_e->SetTitle(title);
    graph_e->SetMarkerColor(kBlue);
    graph_e->GetYaxis()->SetRangeUser(0.0, 1.0);
    graph_e->Draw("APL");

    // Create second graph for purities
    TGraph* graph_p = new TGraph(x.size(), x.data(), purities.data());
    graph_p->SetMarkerStyle(22);
    graph_p->SetMarkerSize(1.5);
    graph_p->SetLineWidth(2);
    graph_p->SetLineColor(kRed);
    graph_p->SetMarkerColor(kRed);
    graph_p->Draw("PL same");

    // Set axis titles and limits
    graph_e->GetXaxis()->SetTitle("Cut Number");
    graph_e->GetYaxis()->SetTitle("Efficiency / Purity");
    graph_e->GetXaxis()->SetLimits(0, 4);
    graph_e->GetYaxis()->SetLimits(0, 1);

    // Create legend
    TLegend* legend = new TLegend(0.75, 0.75, 0.9, 0.9);
    legend->AddEntry(graph_e, "Efficiency", "lp");
    legend->AddEntry(graph_p, "Purity", "lp");
    legend->Draw();

    // Save canvas to file
    canvas->SaveAs(outputFileName);
    delete canvas;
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

void numuCC1cpi1npi (const char* inputFileName, const char* outputFileName, const char* inputDirectoryName = "nuselection", const char* inputTreeName = "NeutrinoSelectionFilter",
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

    Float_t weightSpline;
    Float_t weightTune;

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
    Float_t match_FC = 0;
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
    wirecellTree6->SetBranchAddress("match_isFC", &match_FC);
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
    bool pand_selected = false;
    bool lant_selected = false;
    bool either_selected = false;
    bool hybrid_selected = false;
    bool wc_selected = false;
    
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

    Int_t n_signal = 0;
    Int_t n_pand_selected = 0;
    Int_t n_lant_selected = 0;
    Int_t n_wc_selected = 0;
    Int_t either_selected_count = 0;
    Int_t hybrid_selected_count = 0;

    Int_t true_pand_positives = 0;
    Int_t false_pand_positives = 0;
    Int_t false_pand_negatives = 0;
    Int_t true_lant_positives = 0;
    Int_t false_lant_positives = 0;
    Int_t false_lant_negatives = 0;
    Int_t true_wc_positives = 0;
    Int_t false_wc_positives = 0;
    Int_t false_wc_negatives = 0;
    Int_t true_either_positives = 0;
    Int_t false_either_positives = 0;
    Int_t false_either_negatives = 0;
    Int_t true_hybrid_positives = 0;
    Int_t false_hybrid_positives = 0;
    Int_t false_hybrid_negatives = 0;

    Int_t presel_pand_tp = 0;
    Int_t presel_pand_fp = 0;
    Int_t presel_pand_fn = 0;
    Int_t presel_lant_tp = 0;
    Int_t presel_lant_fp = 0;
    Int_t presel_lant_fn = 0;
    Int_t either_presel_tp = 0;
    Int_t either_presel_fp = 0;
    Int_t either_presel_fn = 0;
    Int_t hybrid_presel_tp = 0;
    Int_t hybrid_presel_fp = 0;
    Int_t hybrid_presel_fn = 0;
    Int_t wc_presel_tp = 0;
    Int_t wc_presel_fp = 0;
    Int_t wc_presel_fn = 0;

    Int_t n_lant_pand_presel = 0;
    Int_t n_all_presel = 0;
    Int_t n_lant_presel = 0;
    Int_t n_pand_presel = 0;
    Int_t n_either_presel = 0;
    Int_t n_hybrid_presel = 0;
    Int_t n_wc_presel = 0;

    Int_t cpion_pand_tp = 0;
    Int_t cpion_pand_fp = 0;
    Int_t cpion_pand_fn = 0;
    Int_t cpion_lant_tp = 0;
    Int_t cpion_lant_fp = 0;
    Int_t cpion_lant_fn = 0;
    Int_t cpion_either_tp = 0;
    Int_t cpion_either_fp = 0;
    Int_t cpion_either_fn = 0;
    Int_t cpion_hybrid_tp = 0;
    Int_t cpion_hybrid_fp = 0;
    Int_t cpion_hybrid_fn = 0;
    Int_t cpion_wc_tp = 0;
    Int_t cpion_wc_fp = 0;
    Int_t cpion_wc_fn = 0;

    Int_t npion_pand_tp = 0;
    Int_t npion_pand_fp = 0;
    Int_t npion_pand_fn = 0;
    Int_t npion_lant_tp = 0;
    Int_t npion_lant_fp = 0;
    Int_t npion_lant_fn = 0;
    Int_t npion_either_tp = 0;
    Int_t npion_either_fp = 0;
    Int_t npion_either_fn = 0;
    Int_t npion_hybrid_tp = 0;
    Int_t npion_hybrid_fp = 0;
    Int_t npion_hybrid_fn = 0;
    Int_t npion_wc_tp = 0;
    Int_t npion_wc_fp = 0;
    Int_t npion_wc_fn = 0;

    //parameters for pid purity and efficiency calculation
    int n_true_muons = 0;
    int n_true_cpis = 0;
    int n_true_npis = 0;
    int n_true_muons_pand = 0;
    int n_true_cpis_pand = 0;
    int n_true_npis_pand = 0;
    int n_true_muons_lant = 0;
    int n_true_cpis_lant = 0;
    int n_true_npis_lant = 0;
    int n_true_muons_either = 0;
    int n_true_cpis_either = 0;
    int n_true_npis_either = 0;
    int n_true_muons_hybrid = 0;
    int n_true_cpis_hybrid = 0;
    int n_true_npis_hybrid = 0;
    int n_true_muons_wc = 0;
    int n_true_cpis_wc = 0;
    int n_true_npis_wc = 0;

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

        Float_t weight = weightSpline * weightTune;
        if (!(std::isfinite(weight) && weight >= 0. && weight <= 30.)) weight = 1.0; //check for unphysical weight values and set to 1 if found

        // Reset signal and selected flags for each event
        signal = false;
        pand_selected = false;
        lant_selected = false;
        either_selected = false;
        wc_selected = false;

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
            n_true_muons++;
        } 
        if (numu_cc && in_fv && n_pi_plus == 1 && cPi_above_threshold) {
            true_cpi = true;
            n_true_cpis++;
        }
        if (numu_cc && in_fv && n_pi_zero == 1 && nPi_above_threshold) {
            true_npi = true;
            n_true_npis++;
        }

        if (numu_cc && in_fv && n_pi_plus == 1 && n_pi_zero == 1 && muon_mom_above_threshold && cPi_above_threshold && nPi_above_threshold && n_muons == 1) {
            signal = true;
            n_signal++;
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
        Int_t sublead_shower_idx2_pand = BOGUS_INDEX;
        Int_t shower_idx_pand = BOGUS_INDEX;
        float E_shr1_pand = 0;
        float E_shr2_pand = 0;
        float E_shr3_pand = 0;
        Int_t n_cpions_pand = 0;
        Int_t n_npions_pand = 0;
        Int_t n_muons_pand = 0;
        Int_t n_showers_pand = 0;
        Int_t n_mips_pand = 0;
        Int_t n_photons_pand = 0;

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

                    }
                    else continue; //fail energy cuts
                }
                else {
                    if (E_mcs >= MUON_E_MCS_MIN_CUT && trkLen > MUON_UNCONTAINED_LENGTH_CUT) {
                        //pass energy cut
                        muon_candidate_indices_pand.push_back(i);
                        muon_lengths.push_back(trkLen);
                        n_muons_pand++;
                        output_mu_E_pand = E_mcs;
                        output_mu_p_pand = std::sqrt(E_mcs*E_mcs - MUON_MASS*MUON_MASS);
                        pand_muon_true_pdg.push_back(true_pdg);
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

        bool presel_pand = (nslice == 1 && topological_score > TOPO_SCORE_CUT && cosmic_impact_parameter > COSMIC_IP_CUT && in_fv_reco_pand && contained_fraction > CONTAINED_FRAC && muon_candidate_idx_pand != BOGUS_INDEX);

        if (presel_pand) {
            n_pand_presel++;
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
                if (gen == 2 && trk_score_val > TRACK_SCORE_CUT && mip_frac > CHARGED_PI_MIP_CUT && hip_frac < CHARGED_PI_HIP_CUT){
                    if (i != muon_candidate_idx_pand && trkLen > PION_MIN_LENGTH_CUT && trkLen < PION_MAX_LENGTH_CUT){ //skip if this track is the muon candidate //apply length cut to help separate from protons, muons, and misreconstructed tracks
                        float mom = std::sqrt(trkMomMuMCS*trkMomMuMCS + trkMomMuRange*trkMomMuRange)/2; //take average of MCS and range momentum as an estimate of true momentum, and apply cut to help separate from muons and misreconstructed tracks
                        if (mom > CHARGED_PI_MOM_CUT && isContained) { //apply momentum cut to help separate from protons and misreconstructed tracks //require pion candidate to be contained to help separate from misreconstructed tracks and protons (since protons are more likely to be contained than pions, and misreconstructed tracks are more likely to be uncontained than pions)
                            pion_candidate_idx_pand = i;
                            n_cpions_pand++;
                            output_cpi_E_pand = std::sqrt(mom*mom + PI_PLUS_MASS*PI_PLUS_MASS);
                            output_cpi_p_pand = mom;
                            pand_charged_pi_true_pdg.push_back(true_pdg);
                        }
                    }
                }

                //pi0 candidate
                //shower_idx_pand = BOGUS_INDEX;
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
                        if (lead_shower_idx_pand == BOGUS_INDEX) {
                            lead_shower_idx_pand = i;
                            E_shr1_pand = energy;
                        }
                        else if (sublead_shower_idx_pand == BOGUS_INDEX) {
                            sublead_shower_idx_pand = i;
                            E_shr2_pand = energy;
                        }
                        else if (sublead_shower_idx2_pand == BOGUS_INDEX) {
                            sublead_shower_idx2_pand = i;
                            E_shr3_pand = energy;
                        }
                        
                        if (shower_idx_pand == BOGUS_INDEX) {
                            shower_idx_pand = i;
                            E_shr1_pand = energy;
                        }
                        else{
                            float E_shr2 = energy;
                        /*
                        TVector3 dir1(shr_px->at(i), shr_py->at(i), shr_pz->at(i));
                        TVector3 dir2(shr_px->at(shower_idx_pand), shr_py->at(shower_idx_pand), shr_pz->at(shower_idx_pand));
                        float openangle = dir1.Angle(dir2);
                        
                        if (openangle > SHOWER_OPEN_ANGLE_CUT) continue; //apply open angle cut to help separate from single showers and misreconstructed tracks
                        float invMass = std::sqrt(2*E_shr1_pand*E_shr2*(1-cos(openangle)));
                        if (invMass < NEUTRAL_PI_INVARM_MIN_CUT || invMass > NEUTRAL_PI_INVARM_MAX_CUT) continue; //apply invariant mass cut to help separate from single showers and misreconstructed tracks
                        */
                            if (E_shr1_pand > NEUTRAL_PI_SHR1_ENERGY_CUT || E_shr2 > NEUTRAL_PI_SHR1_ENERGY_CUT) { //apply energy cuts on both showers to help separate from single showers and misreconstructed tracks
                                if (E_shr1_pand > E_shr2) {
                                    lead_shower_idx_pand = i;
                                    sublead_shower_idx_pand = shower_idx_pand;
                                }
                                else {
                                    lead_shower_idx_pand = shower_idx_pand;
                                    sublead_shower_idx_pand = i;
                                }
                            
                                n_npions_pand++;
                                output_npi_E_pand = E_shr1_pand + E_shr2;
                                output_npi_p_pand = std::sqrt(output_npi_E_pand*output_npi_E_pand - PI_ZERO_MASS*PI_ZERO_MASS);
                                shower_idx_pand = BOGUS_INDEX; //reset shower index for next pi0 candidate
                                E_shr1_pand = 0;
                            }
                        }
                    }
                }
            }

            /*
            if (n_photons_pand >= 3){
                Float_t E_tot = E_shr1_pand + E_shr2_pand + E_shr3_pand;
                if (E_tot > NEUTRAL_PI_ENERGY_CUT){
                    n_npions_pand++;
                    output_npi_E_pand = E_tot;
                    output_npi_p_pand = std::sqrt(E_tot*E_tot - PI_ZERO_MASS*PI_ZERO_MASS);
                }
            }*/
            
            
            //pi0 candidate if only one shower passes selection (to help with efficiency, since pi0 reconstruction is not very efficient and we don't want to lose too many signal events, but still want to apply some selection to help with purity)
            if (n_npions_pand == 0 && shower_idx_pand != BOGUS_INDEX){
                float energy = 0;
                if (shr_energy_u->at(shower_idx_pand) > 0){
                    energy += shr_energy_u->at(shower_idx_pand)*0.001; //convert from MeV to GeV
                }
                if (shr_energy_v->at(shower_idx_pand) > 0){
                    energy += shr_energy_v->at(shower_idx_pand)*0.001; //convert from MeV to GeV
                }
                if (shr_energy_y->at(shower_idx_pand) > 0){
                    energy += shr_energy_y->at(shower_idx_pand)*0.001; //convert from MeV to GeV
                }
                if (shr_dedx_y->at(shower_idx_pand)> NEUTRAL_PI_ONESHR_DEDX_CUT && energy > NEUTRAL_PI_ONESHR_ENERGY_CUT){
                    n_npions_pand = 1;
                    output_npi_E_pand = energy;
                    output_npi_p_pand = std::sqrt(energy*energy - PI_ZERO_MASS*PI_ZERO_MASS);
                    lead_shower_idx_pand = shower_idx_pand;
                }
            }
        }
        
        // Apply final selection:
        if (presel_pand && n_cpions_pand == 1 && n_npions_pand == 1 && n_mips_pand == 2){//require exactly 2 mip tracks 
            pand_selected = true;
            n_pand_selected++;
            output_pand_selected = 1;
            if (true_muon) n_true_muons_pand++;
            if (true_cpi) n_true_cpis_pand++;
            if (true_npi) n_true_npis_pand++;
        }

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
        

        //Store results for efficiency and purity calculations
        if (signal && pand_selected) {
            true_pand_positives++;
        }
        else if (!signal && pand_selected) {
            false_pand_positives++;
        }
        else if (signal && !pand_selected) {
            false_pand_negatives++;
        }

        if (presel_pand && signal) {
            presel_pand_tp++;
        }
        else if (presel_pand && !signal) {
            presel_pand_fp++;
        }
        else if (!presel_pand && signal) {
            presel_pand_fn++;
        }

        if(n_cpions_pand == 1 && signal){
            cpion_pand_tp++;
        }
        else if(n_cpions_pand == 1 && !signal){
            cpion_pand_fp++;
        }
        else if(n_cpions_pand != 1 && signal){
            cpion_pand_fn++;
        }

        if(n_npions_pand == 1 && signal){
            npion_pand_tp++;
        }
        else if(n_npions_pand == 1 && !signal){
            npion_pand_fp++;
        }
        else if(n_npions_pand != 1 && signal){
            npion_pand_fn++;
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

            if (!isSecondary && trkDistToVtx < MUON_LANTERN_VTX_DISTANCE_CUT) {
                if(mu_score > MUON_SCORE_CUT && trkLen > MUON_LENGTH_CUT && reco_energy > MUON_E_RANGE_MIN_CUT){ //apply loose cuts on muon candidates to help separate from misreconstructed tracks, since lantern reconstruction is not very good and we want to be efficient in finding muons for the preselection, but still want to apply some cuts to help with purity
                    if (isContained && reco_energy > MUON_E_RANGE_MAX_CUT) continue; //apply energy cut for contained tracks to help separate from misreconstructed tracks
                    if (!isContained && trkLen < MUON_UNCONTAINED_LENGTH_CUT) continue; //apply length cut for uncontained tracks to help separate from misreconstructed tracks
                    if (!isContained && reco_energy < MUON_E_MCS_MIN_CUT) continue; //apply energy cut for uncontained tracks to help separate from misreconstructed tracks
                    muon_candidate_indices_lant.push_back(j);
                    muon_scores_lant.push_back(mu_score);
                    n_muons_lant++;
                    output_mu_E_lant = reco_energy;
                    output_mu_p_lant = muMom;
                    lant_muon_true_pdg.push_back(true_pdg);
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
        bool presel_lant = (foundVertex==1 && vtx_score > VERTEX_SCORE_CUT && vtxIsFiducial==1 && lant_in_fv && vtxFracHitsOnCosmic < COSMIC_FRAC_CUT && muon_candidate_idx_lant != BOGUS_INDEX && n_contained_tracks >= 1); 


        if (presel_lant){
            n_lant_presel++;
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

                if (!isSecondary && trkDistToVtx < MUON_LANTERN_VTX_DISTANCE_CUT) {
                    if (pi_score > CHARGED_PI_SCORE_CUT && trkLen > PION_MIN_LENGTH_CUT && trkLen < PION_MAX_LENGTH_CUT && piMom > CHARGED_PI_MOM_CUT){
                        if (j != muon_candidate_idx_lant && isContained) { //skip if this track is the muon candidate //apply containment cut to help separate from misreconstructed tracks, since pion reconstruction is not very good for uncontained tracks
                            pion_candidate_idx_lant = j;
                            n_cpions_lant++;
                            output_cpi_E_lant = reco_energy;
                            output_cpi_p_lant = piMom;
                            lant_charged_pi_true_pdg.push_back(true_pdg);
                        }
                    }
                }
            }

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
                    /*
                    float dirX1 = lantern_shr_dirX[current_leading_shower_idx];
                    float dirY1 = lantern_shr_dirY[current_leading_shower_idx];
                    float dirZ1 = lantern_shr_dirZ[current_leading_shower_idx];
                    float dirX2 = lantern_shr_dirX[current_subleading_shower_idx];
                    float dirY2 = lantern_shr_dirY[current_subleading_shower_idx];
                    float dirZ2 = lantern_shr_dirZ[current_subleading_shower_idx];
                    TVector3 dir1(dirX1, dirY1, dirZ1);
                    TVector3 dir2(dirX2, dirY2, dirZ2);
                    float openangle = dir1.Angle(dir2);
                    if (openangle < SHOWER_OPEN_ANGLE_CUT) continue; //apply open angle cut to help separate from single showers and misreconstructed tracks
                    float invMass = std::sqrt(2*E1*E2*(1-cos(openangle)));
                    if (invMass < NEUTRAL_PI_INVARM_MIN_CUT || invMass > NEUTRAL_PI_INVARM_MAX_CUT) continue; //apply invariant mass cut to help separate from single showers and misreconstructed tracks
                    */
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

        }

        // Apply final selection: exactly 1 muon, 1 charged pion, and 1 neutral pion
        if (presel_lant && n_cpions_lant == 1 && n_npions_lant == 1 && n_mips_lant == 2){
            lant_selected = true;
            n_lant_selected++;
            output_lant_selected = 1;
            if (true_muon) n_true_muons_lant++;
            if (true_cpi) n_true_cpis_lant++;
            if (true_npi) n_true_npis_lant++;
        }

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

        //Store results for efficiency and purity calculations
        if (signal && lant_selected) {
            true_lant_positives++;
        }
        else if (!signal && lant_selected) {
            false_lant_positives++;
        }
        else if (signal && !lant_selected) {
            false_lant_negatives++;
        }

        if (presel_lant && signal) {
            presel_lant_tp++;
        }
        else if (presel_lant && !signal) {
            presel_lant_fp++;
        }
        else if (!presel_lant && signal) {
            presel_lant_fn++;
        }

        if(n_cpions_lant == 1 && signal){
            cpion_lant_tp++;
        }
        else if(n_cpions_lant == 1 && !signal){
            cpion_lant_fp++;
        }
        else if(n_cpions_lant != 1 && signal){
            cpion_lant_fn++;
        }

        if(n_npions_lant == 1 && signal){
            npion_lant_tp++;
        }
        else if(n_npions_lant == 1 && !signal){
            npion_lant_fp++;
        }
        else if(n_npions_lant != 1 && signal){
            npion_lant_fn++;
        }

        //check how many events pass both preselection
        if (presel_pand && presel_lant){
            n_lant_pand_presel++;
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

            if (distToVtx < MUON_LANTERN_VTX_DISTANCE_CUT && pdg == MUON && trk_len > MUON_LENGTH_CUT && reco_energy > MUON_E_RANGE_MIN_CUT) {
                if (isContained && reco_energy > MUON_E_RANGE_MAX_CUT) continue; //apply energy cut for contained tracks to help separate from misreconstructed tracks
                if (!isContained && trk_len < MUON_UNCONTAINED_LENGTH_CUT) continue; //apply length cut for uncontained tracks to help separate from misreconstructed tracks
                if (!isContained && reco_energy < MUON_E_MCS_MIN_CUT) continue; //apply energy cut for uncontained tracks to help separate from misreconstructed tracks
                muon_candidate_indices_wc.push_back(j);
                muon_scores_wc.push_back(trk_len); //use track length as score for muon candidate selection, since longer tracks are more likely to be muons
                n_muons_wc++;
                output_mu_E_wc = reco_energy;
                output_mu_p_wc = mom;
                
                wc_muon_true_pdg.push_back(true_pdg);
                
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

        //presel_wc = (in_fv_wc && muon_candidate_idx_wc != BOGUS_INDEX && gen_nu && n_cont_wc >= 1); 
        presel_wc = (in_fv_wc && muon_candidate_idx_wc != BOGUS_INDEX && other_presel && n_cont_wc >= 1); 
       
        //pion candidate selection if passes preselection
        if (presel_wc){
            Int_t current_leading_shower_idx = BOGUS_INDEX;
            Int_t current_subleading_shower_idx = BOGUS_INDEX;
            n_wc_presel++;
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

                if(distToVtx < MUON_LANTERN_VTX_DISTANCE_CUT && trk_len > PION_MIN_LENGTH_CUT && trk_len < PION_MAX_LENGTH_CUT && (pdg == PI_PLUS || pdg == MUON) && isContained && mom > CHARGED_PI_MOM_CUT){
                    n_cpions_wc++;
                    pion_candidate_idx_wc = j;
                    output_cpi_E_wc = reco_energy;
                    output_cpi_p_wc = mom;
                    wc_charged_pi_true_pdg.push_back(true_pdg);
                }

            }

            if (kine_pi0_flag == 1){
                if (kine_pi0_e1 > NEUTRAL_PI_SHR1_ENERGY_CUT && kine_pi0_e2 > NEUTRAL_PI_SHR2_ENERGY_CUT && kine_pi0_mass * 0.001 > NEUTRAL_PI_INVARM_MIN_CUT && kine_pi0_mass * 0.001 < NEUTRAL_PI_INVARM_MAX_CUT && kine_pi0_openangle < SHOWER_OPEN_ANGLE_CUT && kine_pi0_openangle > 0 && kine_pi0_conv1_dist < NEUTRAL_PI_CONV_DIST_CUT_1 && kine_pi0_conv2_dist < NEUTRAL_PI_CONV_DIST_CUT_2){
                    n_npions_wc++;
                    output_npi_E_wc = (kine_pi0_e1 + kine_pi0_e2) * 0.001; //convert from MeV to GeV
                    output_npi_p_wc = std::sqrt(output_npi_E_wc*output_npi_E_wc - PI_ZERO_MASS*PI_ZERO_MASS);
                }
            }
        }

        //wirecell final selection: exactly 1 muon, 1 charged pion, and 1 neutral pion
        if (presel_wc && n_cpions_wc == 1 && n_npions_wc == 1 && n_mips_wc == 2){
            wc_selected = true;
            n_wc_selected++;
            output_wc_selected = 1;
            if (true_muon) n_true_muons_wc++;
            if (true_cpi) n_true_cpis_wc++;
            if (true_npi) n_true_npis_wc++;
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

        //Store results for efficiency and purity calculations
        if (signal && wc_selected) {
            true_wc_positives++;
        }
        else if (!signal && wc_selected) {
            false_wc_positives++;
        }
        else if (signal && !wc_selected) {
            false_wc_negatives++;
        }

        if (presel_wc && signal) {
            wc_presel_tp++;
        }
        else if (presel_wc && !signal) {
            wc_presel_fp++;
        }
        else if (!presel_wc && signal) {
            wc_presel_fn++;
        }

        if(n_cpions_wc == 1 && signal){
            cpion_wc_tp++;
        }
        else if(n_cpions_wc == 1 && !signal){
            cpion_wc_fp++;
        }
        else if(n_cpions_wc != 1 && signal){
            cpion_wc_fn++;
        }

        if(n_npions_wc == 1 && signal){
            npion_wc_tp++;
        }
        else if(n_npions_wc == 1 && !signal){
            npion_wc_fp++;
        }
        else if(n_npions_wc != 1 && signal){
            npion_wc_fn++;
        }

        //check how many events pass all preselection
        if (presel_pand && presel_lant && presel_wc){
            n_all_presel++;
        }


        //final selection based on either Pandora, Lantern or WC
        if (lant_selected || pand_selected || wc_selected){
            either_selected = true;
            either_selected_count++;
            output_either_selected = 1;
            if (true_muon) n_true_muons_either++;
            if (true_cpi) n_true_cpis_either++;
            if (true_npi) n_true_npis_either++;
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

        bool either_presel = false;
        bool either_cpion = false;
        bool either_npion = false;

        if(presel_pand || presel_lant || presel_wc){
            either_presel = true;
            n_either_presel++;
        }

        if (n_cpions_pand==1||n_cpions_lant==1||n_cpions_wc==1){
            either_cpion = true;
        }

        if (n_npions_pand==1||n_npions_lant==1||n_npions_wc==1){
            either_npion = true;
        }

        //efficiency and purity for or selection
        if(signal && either_selected){
            true_either_positives++;
        }
        else if(!signal && either_selected){
            false_either_positives++;
        }
        else if(signal && !either_selected){
            false_either_negatives++;
        }

        if(signal && either_presel){
            either_presel_tp++;
        }
        else if(!signal && either_presel){
            either_presel_fp++;
        }
        else if(signal && !either_presel){
            either_presel_fn++;
        }

        if (either_cpion && signal){
            cpion_either_tp++;
        }
        else if(either_cpion && !signal){
            cpion_either_fp++;
        }
        else if(!either_cpion && signal){
            cpion_either_fn++;
        }

        if(either_npion && signal){
            npion_either_tp++;
        }
        else if(either_npion && !signal){
            npion_either_fp++;
        }
        else if(!either_npion && signal){
            npion_either_fn++;
        }

        //reset flags for hybrid selection
        hybrid_selected = false;
        bool hybrid_presel = false;
        bool hybrid_cpion = false;
        bool hybrid_npion = false;

        if (presel_pand || presel_lant || presel_wc){
            hybrid_presel = true;
        }

        if ((n_cpions_lant == 1 && n_mips_lant == 2 && n_cpions_pand < 2 && n_cpions_wc < 2) || (n_cpions_pand == 1 && n_mips_pand == 2 && n_cpions_lant < 2 && n_cpions_wc < 2) || (n_cpions_wc == 1 && n_mips_wc == 2 && n_cpions_pand < 2 && n_cpions_lant < 2)){ //require exactly 1 charged pion candidate from either Pandora or Lantern, and if there are charged pion candidates from both
            hybrid_cpion = true;
        }

        if ((n_npions_pand == 1 && n_npions_lant < 2 && n_npions_wc < 2) || (n_npions_lant == 1 && n_npions_pand < 2 && n_npions_wc < 2) || (n_npions_wc == 1 && n_npions_pand < 2 && n_npions_lant < 2)){ //require exactly 1 neutral pion candidate from either Pandora or Lantern
            hybrid_npion = true;
        }

        //selection where neutral pion selection with pandora and charged pion with lantern
        if (hybrid_cpion && hybrid_npion){
            hybrid_selected = true;
            hybrid_selected_count++;
            if (true_muon) n_true_muons_hybrid++;
            if (true_cpi) n_true_cpis_hybrid++;
            if (true_npi) n_true_npis_hybrid++;
        }
        if (hybrid_selected && signal){
            true_hybrid_positives++;
        }
        else if (hybrid_selected && !signal){
            false_hybrid_positives++;
        }
        else if (!hybrid_selected && signal){
            false_hybrid_negatives++;
        }

        if (hybrid_presel && signal){
            hybrid_presel_tp++;
        }
        else if (hybrid_presel && !signal){
            hybrid_presel_fp++;
        }
        else if (!hybrid_presel && signal){
            hybrid_presel_fn++;
        }

        if (hybrid_cpion && signal){
            cpion_hybrid_tp++;
        }
        else if(hybrid_cpion && !signal){
            cpion_hybrid_fp++;
        }
        else if(!hybrid_cpion && signal){
            cpion_hybrid_fn++;
        }

        if (hybrid_npion && signal){
            npion_hybrid_tp++;
        }
        else if(hybrid_npion && !signal){
            npion_hybrid_fp++;
        }
        else if(!hybrid_npion && signal){
            npion_hybrid_fn++;
        }

        //fill NuE histogram for hybrid selected events
        if (hybrid_selected){
            if (nu_e > 0) { //skip unphysical values

                if (signal)             hybridNuE["Signal"]->Fill(nu_e, weight);
                else if (unknown)       hybridNuE["Unknown"]->Fill(nu_e, weight);
                else if (oofv)          hybridNuE["OOFV"]->Fill(nu_e, weight);
                else if (nc1cpi1npi)    hybridNuE["NC1#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (ncother)       hybridNuE["NCOther"]->Fill(nu_e, weight);
                else if (ccnue)         hybridNuE["CC#nu_{e}"]->Fill(nu_e, weight);
                else if (ccother)       hybridNuE["CCOther"]->Fill(nu_e, weight);
                else if (cc2cpi1npi)    hybridNuE["CC2#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi2npi)    hybridNuE["CC1#pi^{+/-}2#pi^{0}"]->Fill(nu_e, weight);
                else if (cc1cpi0npi)    hybridNuE["CC1#pi^{+/-}0#pi^{0}"]->Fill(nu_e, weight);
                else if (CC0cpi1npi)    hybridNuE["CC0#pi^{+/-}1#pi^{0}"]->Fill(nu_e, weight);
                else if (cc0pi)         hybridNuE["CC0#pi"]->Fill(nu_e, weight);
            }
        }
        

    }

    //calculate efficiency and purity for pandora selection
    double efficiency_pand = static_cast<double>(true_pand_positives) / (true_pand_positives + false_pand_negatives);
    double purity_pand = static_cast<double>(true_pand_positives) / (true_pand_positives + false_pand_positives);
    double presel_efficiency_pand = static_cast<double>(presel_pand_tp) / (presel_pand_tp + presel_pand_fn);
    double presel_purity_pand = static_cast<double>(presel_pand_tp) / (presel_pand_tp + presel_pand_fp);
    double cpion_cut_efficiency_pand = static_cast<double>(cpion_pand_tp) / (cpion_pand_tp + cpion_pand_fn);
    double cpion_cut_purity_pand = static_cast<double>(cpion_pand_tp) / (cpion_pand_tp + cpion_pand_fp);
    double npion_cut_efficiency_pand = static_cast<double>(npion_pand_tp) / (npion_pand_tp + npion_pand_fn);
    double npion_cut_purity_pand = static_cast<double>(npion_pand_tp) / (npion_pand_tp + npion_pand_fp);

    //calculate efficiency and purity for lantern selection
    double efficiency_lant = static_cast<double>(true_lant_positives) / (true_lant_positives + false_lant_negatives);
    double purity_lant = static_cast<double>(true_lant_positives) / (true_lant_positives + false_lant_positives);
    double presel_efficiency_lant = static_cast<double>(presel_lant_tp) / (presel_lant_tp + presel_lant_fn);
    double presel_purity_lant = static_cast<double>(presel_lant_tp) / (presel_lant_tp + presel_lant_fp);
    double cpion_cut_efficiency_lant = static_cast<double>(cpion_lant_tp) / (cpion_lant_tp + cpion_lant_fn);
    double cpion_cut_purity_lant = static_cast<double>(cpion_lant_tp) / (cpion_lant_tp + cpion_lant_fp);
    double npion_cut_efficiency_lant = static_cast<double>(npion_lant_tp) / (npion_lant_tp + npion_lant_fn);
    double npion_cut_purity_lant = static_cast<double>(npion_lant_tp) / (npion_lant_tp + npion_lant_fp);

    //calculate efficiency and purity for wirecell selection
    double efficiency_wc = static_cast<double>(true_wc_positives) / (true_wc_positives + false_wc_negatives);
    double purity_wc = static_cast<double>(true_wc_positives) / (true_wc_positives + false_wc_positives);
    double presel_efficiency_wc = static_cast<double>(wc_presel_tp) / (wc_presel_tp + wc_presel_fn);
    double presel_purity_wc = static_cast<double>(wc_presel_tp) / (wc_presel_tp + wc_presel_fp);
    double cpion_cut_efficiency_wc = static_cast<double>(cpion_wc_tp) / (cpion_wc_tp + cpion_wc_fn);
    double cpion_cut_purity_wc = static_cast<double>(cpion_wc_tp) / (cpion_wc_tp + cpion_wc_fp);
    double npion_cut_efficiency_wc = static_cast<double>(npion_wc_tp) / (npion_wc_tp + npion_wc_fn);
    double npion_cut_purity_wc = static_cast<double>(npion_wc_tp) / (npion_wc_tp + npion_wc_fp);

    //calculate efficiency and purity for either selection
    double either_presel_efficiency = static_cast<double>(either_presel_tp) / (either_presel_tp + either_presel_fn);
    double either_presel_purity = static_cast<double>(either_presel_tp) / (either_presel_tp + either_presel_fp);
    double either_cpion_cut_efficiency = static_cast<double>(cpion_either_tp) / (cpion_either_tp + cpion_either_fn);
    double either_cpion_cut_purity = static_cast<double>(cpion_either_tp) / (cpion_either_tp + cpion_either_fp);
    double either_npion_cut_efficiency = static_cast<double>(npion_either_tp) / (npion_either_tp + npion_either_fn);
    double either_npion_cut_purity = static_cast<double>(npion_either_tp) / (npion_either_tp + npion_either_fp);
    double either_selected_efficiency = static_cast<double>(true_either_positives) / (true_either_positives + false_either_negatives);
    double either_selected_purity = static_cast<double>(true_either_positives) / (true_either_positives + false_either_positives);

    //calculate efficiency and purity for hybrid selection
    double hybrid_efficiency = static_cast<double>(true_hybrid_positives) / (true_hybrid_positives + false_hybrid_negatives);
    double hybrid_purity = static_cast<double>(true_hybrid_positives) / (true_hybrid_positives + false_hybrid_positives);
    double hybrid_presel_efficiency = static_cast<double>(hybrid_presel_tp) / (hybrid_presel_tp + hybrid_presel_fn);
    double hybrid_presel_purity = static_cast<double>(hybrid_presel_tp) / (hybrid_presel_tp + hybrid_presel_fp);
    double hybrid_cpion_cut_efficiency = static_cast<double>(cpion_hybrid_tp) / (cpion_hybrid_tp + cpion_hybrid_fn);
    double hybrid_cpion_cut_purity = static_cast<double>(cpion_hybrid_tp) / (cpion_hybrid_tp + cpion_hybrid_fp);
    double hybrid_npion_cut_efficiency = static_cast<double>(npion_hybrid_tp) / (npion_hybrid_tp + npion_hybrid_fn);
    double hybrid_npion_cut_purity = static_cast<double>(npion_hybrid_tp) / (npion_hybrid_tp + npion_hybrid_fp);

    //pid purity and efficiency calculations
    double pand_muon_efficiency = static_cast<double>(n_true_muons_pand) / n_true_muons;
    double pand_muon_purity = static_cast<double>(n_true_muons_pand) / (n_pand_selected);
    double pand_cpion_efficiency = static_cast<double>(n_true_cpis_pand) / n_true_cpis;
    double pand_cpion_purity = static_cast<double>(n_true_cpis_pand) / (n_pand_selected);
    double pand_npion_efficiency = static_cast<double>(n_true_npis_pand) / n_true_npis;
    double pand_npion_purity = static_cast<double>(n_true_npis_pand) / (n_pand_selected);
    double lant_muon_efficiency = static_cast<double>(n_true_muons_lant) / n_true_muons;
    double lant_muon_purity = static_cast<double>(n_true_muons_lant) / (n_lant_selected);
    double lant_cpion_efficiency = static_cast<double>(n_true_cpis_lant) / n_true_cpis;
    double lant_cpion_purity = static_cast<double>(n_true_cpis_lant) / (n_lant_selected);
    double lant_npion_efficiency = static_cast<double>(n_true_npis_lant) / n_true_npis;
    double lant_npion_purity = static_cast<double>(n_true_npis_lant) / (n_lant_selected);
    double wc_muon_efficiency = static_cast<double>(n_true_muons_wc) / n_true_muons;
    double wc_muon_purity = static_cast<double>(n_true_muons_wc) / (n_wc_selected);
    double wc_cpion_efficiency = static_cast<double>(n_true_cpis_wc) / n_true_cpis;
    double wc_cpion_purity = static_cast<double>(n_true_cpis_wc) / (n_wc_selected);
    double wc_npion_efficiency = static_cast<double>(n_true_npis_wc) / n_true_npis;
    double wc_npion_purity = static_cast<double>(n_true_npis_wc) / (n_wc_selected);
    double either_muon_efficiency = static_cast<double>(n_true_muons_either) / n_true_muons;
    double either_muon_purity = static_cast<double>(n_true_muons_either) / (either_selected_count);
    double either_cpion_efficiency = static_cast<double>(n_true_cpis_either) / n_true_cpis;
    double either_cpion_purity = static_cast<double>(n_true_cpis_either) / (either_selected_count);
    double either_npion_efficiency = static_cast<double>(n_true_npis_either) / n_true_npis;
    double either_npion_purity = static_cast<double>(n_true_npis_either) / (either_selected_count);
    double hybrid_muon_efficiency = static_cast<double>(n_true_muons_hybrid) / n_true_muons;
    double hybrid_muon_purity = static_cast<double>(n_true_muons_hybrid) / (hybrid_selected_count);
    double hybrid_cpion_efficiency = static_cast<double>(n_true_cpis_hybrid) / n_true_cpis;
    double hybrid_cpion_purity = static_cast<double>(n_true_cpis_hybrid) / (hybrid_selected_count);
    double hybrid_npion_efficiency = static_cast<double>(n_true_npis_hybrid) / n_true_npis;
    double hybrid_npion_purity = static_cast<double>(n_true_npis_hybrid) / (hybrid_selected_count);

    double all_presel_frac = (n_all_presel) / (n_either_presel);
    double all_sel_frac = (n_pand_selected + n_lant_selected + n_wc_selected - either_selected_count) / (n_pand_selected + n_lant_selected + n_wc_selected);

    double pot_scale = full_pot / pot;
    double scaled_signal = n_signal * pot_scale;
    double scaled_pand_selected = n_pand_selected * pot_scale;
    double scaled_lant_selected = n_lant_selected * pot_scale;
    double scaled_wc_selected = n_wc_selected * pot_scale;
    double scaled_either_selected = either_selected_count * pot_scale;
    double scaled_hybrid_selected = hybrid_selected_count * pot_scale;

    //print results
    std::cout << "Number of signal events: " << n_signal << std::endl;
    std::cout << "Number of selected pandora events: " << n_pand_selected << std::endl;
    std::cout << "Number of selected Lantern events: " << n_lant_selected << std::endl;
    std::cout << "Number of selected wirecell events: " << n_wc_selected << std::endl;
    std::cout << "Number of selected either events: " << either_selected_count << std::endl;
    std::cout << "Number of selected hybrid events: " << hybrid_selected_count << std::endl;

    std::cout << "Scaled number of signal events (to full POT): " << scaled_signal << std::endl;
    std::cout << "Scaled number of selected pandora events (to full POT): " << scaled_pand_selected << std::endl;
    std::cout << "Scaled number of selected Lantern events (to full POT): " << scaled_lant_selected << std::endl;
    std::cout << "Scaled number of selected wirecell events (to full POT): " << scaled_wc_selected << std::endl;
    std::cout << "Scaled number of selected either events (to full POT): " << scaled_either_selected << std::endl;
    std::cout << "Scaled number of selected hybrid events (to full POT): " << scaled_hybrid_selected << std::endl;

    std::cout << "Number of Pandora preselected events: " << n_pand_presel << std::endl;
    std::cout << "Number of Lantern preselected events: " << n_lant_presel << std::endl;
    std::cout << "Number of Wirecell preselected events: " << n_wc_presel << std::endl;
    std::cout << "Number of either preselected events: " << n_either_presel << std::endl;

    std::cout << "Number of Lantern, Pandora and Wirecell preselected events: " << n_all_presel << std::endl;
    std::cout << "Fraction of preselected events that pass Pandora, Lantern and Wirecell preselection: " << all_presel_frac << std::endl;
    std::cout << "Fraction of selected events that pass Pandora, Lantern and Wirecell selection: " << all_sel_frac << std::endl;

    std::cout << "Pandora efficiency: " << efficiency_pand << std::endl;
    std::cout << "Pandora purity: " << purity_pand << std::endl;
    std::cout << "Lantern efficiency: " << efficiency_lant << std::endl;
    std::cout << "Lantern purity: " << purity_lant << std::endl;
    std::cout << "Wirecell efficiency: " << efficiency_wc << std::endl;
    std::cout << "Wirecell purity: " << purity_wc << std::endl;
    std::cout << "either selected Efficiency: " << either_selected_efficiency << std::endl;
    std::cout << "either selected Purity: " << either_selected_purity << std::endl;
    std::cout << "Hybrid Efficiency: " << hybrid_efficiency << std::endl;
    std::cout << "Hybrid Purity: " << hybrid_purity << std::endl;


    std::cout << "Pandora preselection Efficiency: " << presel_efficiency_pand << std::endl;
    std::cout << "Pandora preselection Purity: " << presel_purity_pand << std::endl;
    std::cout << "Lantern preselection Efficiency: " << presel_efficiency_lant << std::endl;
    std::cout << "Lantern preselection Purity: " << presel_purity_lant << std::endl;
    std::cout << "Wirecell preselection Efficiency: " << presel_efficiency_wc << std::endl;
    std::cout << "Wirecell preselection Purity: " << presel_purity_wc << std::endl;
    std::cout << "either preselection Efficiency: " << either_presel_efficiency << std::endl;
    std::cout << "either preselection Purity: " << either_presel_purity << std::endl;
    std::cout << "Hybrid preselection Efficiency: " << hybrid_presel_efficiency << std::endl;
    std::cout << "Hybrid preselection Purity: " << hybrid_presel_purity << std::endl;

    std::cout << "Pandora Charged Pion Cut Efficiency: " << cpion_cut_efficiency_pand << std::endl;
    std::cout << "Pandora Charged Pion Cut Purity: " << cpion_cut_purity_pand << std::endl;
    std::cout << "Lantern Charged Pion Cut Efficiency: " << cpion_cut_efficiency_lant << std::endl;
    std::cout << "Lantern Charged Pion Cut Purity: " << cpion_cut_purity_lant << std::endl;
    std::cout << "Wirecell Charged Pion Cut Efficiency: " << cpion_cut_efficiency_wc << std::endl;
    std::cout << "Wirecell Charged Pion Cut Purity: " << cpion_cut_purity_wc << std::endl;
    std::cout << "either Charged Pion Cut Efficiency: " << either_cpion_cut_efficiency << std::endl;
    std::cout << "either Charged Pion Cut Purity: " << either_cpion_cut_purity << std::endl;
    std::cout << "Hybrid Charged Pion Cut Efficiency: " << hybrid_cpion_cut_efficiency << std::endl;
    std::cout << "Hybrid Charged Pion Cut Purity: " << hybrid_cpion_cut_purity << std::endl;


    std::cout << "Pandora Neutral Pion Cut Efficiency: " << npion_cut_efficiency_pand << std::endl;
    std::cout << "Pandora Neutral Pion Cut Purity: " << npion_cut_purity_pand << std::endl;
    std::cout << "Lantern Neutral Pion Cut Efficiency: " << npion_cut_efficiency_lant << std::endl;
    std::cout << "Lantern Neutral Pion Cut Purity: " << npion_cut_purity_lant << std::endl;
    std::cout << "Wirecell Neutral Pion Cut Efficiency: " << npion_cut_efficiency_wc << std::endl;
    std::cout << "Wirecell Neutral Pion Cut Purity: " << npion_cut_purity_wc << std::endl;
    std::cout << "either Neutral Pion Cut Efficiency: " << either_npion_cut_efficiency << std::endl;
    std::cout << "either Neutral Pion Cut Purity: " << either_npion_cut_purity << std::endl;
    std::cout << "Hybrid Neutral Pion Cut Efficiency: " << hybrid_npion_cut_efficiency << std::endl;
    std::cout << "Hybrid Neutral Pion Cut Purity: " << hybrid_npion_cut_purity << std::endl;
    
    std::cout << "Pandora Muon Purity: " << pand_muon_purity << std::endl;
    std::cout << "Lantern Muon Purity: " << lant_muon_purity << std::endl;
    std::cout << "Wirecell Muon Purity: " << wc_muon_purity << std::endl;
    std::cout << "Either Muon Purity: " << either_muon_purity << std::endl;
    std::cout << "Hybrid Muon Purity: " << hybrid_muon_purity << std::endl;


    std::cout << "Pandora Charged Pion Purity: " << pand_cpion_purity << std::endl;
    std::cout << "Lantern Charged Pion Purity: " << lant_cpion_purity << std::endl;
    std::cout << "Wirecell Charged Pion Purity: " << wc_cpion_purity << std::endl;
    std::cout << "Either Charged Pion Purity: " << either_cpion_purity << std::endl;
    std::cout << "Hybrid Charged Pion Purity: " << hybrid_cpion_purity << std::endl;


    std::cout << "Pandora Neutral Pion Purity: " << pand_npion_purity << std::endl;
    std::cout << "Lantern Neutral Pion Purity: " << lant_npion_purity << std::endl;
    std::cout << "Wirecell Neutral Pion Purity: " << wc_npion_purity << std::endl;
    std::cout << "Either Neutral Pion Purity: " << either_npion_purity << std::endl;
    std::cout << "Hybrid Neutral Pion Purity: " << hybrid_npion_purity << std::endl;

    
    //draw efficiency and purity graphs
    draw_efficiency(presel_efficiency_pand, presel_purity_pand, cpion_cut_efficiency_pand, cpion_cut_purity_pand, efficiency_pand, purity_pand, "Pandora Efficiency and Purity", "outputs/EfficiencyComparison_cpi_pandora.png");
    draw_efficiency(presel_efficiency_pand, presel_purity_pand, npion_cut_efficiency_pand, npion_cut_purity_pand, efficiency_pand, purity_pand, "Pandora Efficiency and Purity", "outputs/EfficiencyComparison_npi_pandora.png");
    draw_efficiency(presel_efficiency_lant, presel_purity_lant, cpion_cut_efficiency_lant, cpion_cut_purity_lant, efficiency_lant, purity_lant, "Lantern Efficiency and Purity", "outputs/EfficiencyComparison_cpi_lantern.png");
    draw_efficiency(presel_efficiency_lant, presel_purity_lant, npion_cut_efficiency_lant, npion_cut_purity_lant, efficiency_lant, purity_lant, "Lantern Efficiency and Purity", "outputs/EfficiencyComparison_npi_lantern.png");
    draw_efficiency(presel_efficiency_wc, presel_purity_wc, cpion_cut_efficiency_wc, cpion_cut_purity_wc, efficiency_wc, purity_wc, "Wirecell Efficiency and Purity", "outputs/EfficiencyComparison_cpi_wirecell.png");
    draw_efficiency(presel_efficiency_wc, presel_purity_wc, npion_cut_efficiency_wc, npion_cut_purity_wc, efficiency_wc, purity_wc, "Wirecell Efficiency and Purity", "outputs/EfficiencyComparison_npi_wirecell.png");
    draw_efficiency(either_presel_efficiency, either_presel_purity,either_cpion_cut_efficiency, either_cpion_cut_purity, either_selected_efficiency, either_selected_purity, "Either Efficiency and Purity", "outputs/EfficiencyComparison_cpi_either.png");
    draw_efficiency(either_presel_efficiency, either_presel_purity, either_npion_cut_efficiency, either_npion_cut_purity, either_selected_efficiency, either_selected_purity, "Either Efficiency and Purity", "outputs/EfficiencyComparison_npi_either.png");
    draw_efficiency(hybrid_presel_efficiency, hybrid_presel_purity, hybrid_cpion_cut_efficiency, hybrid_cpion_cut_purity, hybrid_efficiency, hybrid_purity, "Hybrid Efficiency and Purity", "outputs/EfficiencyComparison_cpi_hybrid.png");
    draw_efficiency(hybrid_presel_efficiency, hybrid_presel_purity, hybrid_npion_cut_efficiency, hybrid_npion_cut_purity, hybrid_efficiency, hybrid_purity, "Hybrid Efficiency and Purity", "outputs/EfficiencyComparison_npi_hybrid.png");


    //draw stacked histogram
    draw_stacked_hist(pandCpiMom, "Pandora Selected Events", "Pion Momentum [GeV]", "outputs/pandora_cpi.png");
    draw_stacked_hist(lantCpiMom, "Lantern Selected Events", "Pion Momentum [GeV]", "outputs/lantern_cpi.png");
    draw_stacked_hist(WCCpiMom, "Wirecell Selected Events", "Pion Momentum [GeV]", "outputs/wirecell_cpi.png");
    draw_stacked_hist(pandNpiMom, "Pandora Selected Events", "Pi0 Momentum [GeV]", "outputs/pandora_npi.png");
    draw_stacked_hist(lantNpiMom, "Lantern Selected Events", "Pi0 Momentum [GeV]", "outputs/lantern_npi.png");
    draw_stacked_hist(WCNpiMom, "Wirecell Selected Events", "Pi0 Momentum [GeV]", "outputs/wirecell_npi.png");
    draw_stacked_hist(pandNuE, "Pandora Selected Events", "Neutrino Energy [GeV]", "outputs/pandora_nuE.png");
    draw_stacked_hist(lantNuE, "Lantern Selected Events", "Neutrino Energy [GeV]", "outputs/lantern_nuE.png");
    draw_stacked_hist(WCNuE, "Wirecell Selected Events", "Neutrino Energy [GeV]", "outputs/wirecell_nuE.png");
    draw_stacked_hist(eitherNuE, "Either Pandora or Lantern Selected Events", "Neutrino Energy [GeV]", "outputs/either_nuE.png");
    draw_stacked_hist(trueNuE, "True Neutrino Energy", "Neutrino Energy [GeV]", "outputs/true_nuE.png");
    draw_stacked_hist(hybridNuE, "Hybrid Selected Events", "Neutrino Energy [GeV]", "outputs/hybrid_nuE.png");

    //save output tree
    outputTree->Write();

    //clean up
    inputFile->Close();
    outputFile->Close();

}