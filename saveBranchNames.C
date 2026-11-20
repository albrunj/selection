/************************
*
*saveBranchNames.C
*
*Author: Albrun Johnson
*Email: albrjohn@iu.edu
*
*Description:
*	Save branch names from TTree into txt file
*
*************************/
void saveBranchNames(const char* inputFileName = "/exp/uboone/data/uboonepro/MCC9.10/wc_processed/BNB/MCC9.10_Run4b_v10_04_07_09_BNB_nu_overlay_surprise_reco2_hist.root", const char* inputDirName = "nuselection", const char* inputTreeName = "NeutrinoSelectionFilter", const char* outputFileName = "MCC9.10_Run4b_v10_04_07_09_BNB_nu_overlay_surprise_reco2_branchNames.txt") {
    
    // open file with TTree
    TFile* inputFile = TFile::Open(inputFileName);
    if (!inputFile || inputFile->IsZombie()) {
        std::cerr << "Error: Could not open file " << inputFileName << std::endl;
        return;
    }
    
    TTree* inputTree = nullptr;
    
    //open tree if directory exists
    if (inputDirName != nullptr){
      // open directory
      TDirectory* inputDir = (TDirectory*)inputFile->Get(inputDirName);
      if (!inputDir) {
        std::cerr << "Error: Could not find directory " << inputDirName << std::endl;
        return;
      }
      //open ttree
      inputTree = (TTree*)inputDir->Get(inputTreeName);
      if (!inputTree) {
        std::cerr << "Error: Could not find tree " << inputTreeName << std::endl;
        return;
      }
    }
    else{
      //open ttree
      inputTree = (TTree*)inputFile->Get(inputTreeName);
      if (!inputTree) {
        std::cerr << "Error: Could not find tree " << inputTreeName << std::endl;
        return;
      }
    }

    // open output file
    std::ofstream out(outputFileName);
    if (!out.is_open()) {
        std::cerr << "Error: Could not open output file " << outputFileName << std::endl;
        return;
    }

    // get branches
    TObjArray* inputBranches = inputTree->GetListOfBranches();
    for (int i = 0; i < inputBranches->GetEntries(); ++i) {
        TBranch* br = (TBranch*)inputBranches->At(i);
        const char* className = br->GetClassName();
        
        if (className && strlen(className) > 0) {
            out << br->GetName() << " : " << className << std::endl;
        } else {
            out << br->GetName() << " : " << br->GetTitle() << std::endl;
        }
    }

    out.close();
    std::cout << "Branch names saved to " << outputFileName << std::endl;
}
