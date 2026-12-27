//-----------------------------------------------------------------------------------------------------------------
// This script is the main program for the stochastic epidemic simulation. It generates a network of cities,
// simulates population mobility and epidemic propagation using the SEIHFR compartmental model. Performs
// multiple simulation runs, calculates average weekly infections and epidemic statistics, generates and saves
// the corresponding plots. It also simulates incubation and survival times using lognormal distributions.
//-----------------------------------------------------------------------------------------------------------------

#include <TPaveText.h>
#include <TSystem.h>
#include <TFile.h>
#include<iostream>
#include<vector>
#include<algorithm>
#include<TRandom3.h>
#include<TCanvas.h>
#include<TH1D.h>
#include<TStyle.h>
#include"Rete.h"
#include"Nodo.h"
#include"Agente.h"
#include"Epidemia.h"
#include"LogNormalEpidemia.h"

using namespace std;

//=============== Main function ===============
void FunzPrincipale() {
  // Initialize the random number generator with a fixed seed.
  TRandom3 rng(12345);
  // Configure the display of histogram statistics.
  gStyle->SetOptStat(1110);
//=============== City network generation =================
  // Initialize the city network with the specified parameters.
Rete ret(5.0, 50.0);
  // Define the number of cities in the network.
 const int ncitta = 45;
  // Generate cities with random coordinates and populations.
  for (int i = 0; i < ncitta; ++i) {
    ret.AggCitta(i, rng.Uniform(0, 45),
		    rng.Uniform(0, 45),
		    rng.Uniform(0, 1000000));
  }
  // Build the network and generate its ROOT representation and plots.
  ret.CostruRete();
  ret.SalvaTTree();
  ret.GeneraRete();
  ret.GeneraFlussoProfilFit();
  // Retrieve the normalized population mobility matrix.
  const auto& m = ret.GetMatriceMobilita();
//============== Epidemic model configuration ==========
  // Define the number of independent simulation runs.
  const int nprove = 50;
  // Set the maximum number of weeks for statistical analysis.
  const int maxsetti = 90;

  // Initialize vectors for weekly infection statistics.
  vector<double> mediaW(maxsetti, 0), sqW(maxsetti, 0);
  // Initialize the average population in each epidemic compartment.
  vector<Stati> mediaS(maxsetti, {0,0,0,0,0,0});
  // Initialize the cumulative epidemic duration.
  double rsum = 0;
  // Track the maximum number of simulated weeks.
  int maxw = 0;
  // Define the epidemiological model parameters.
  params p = {0.128, 0.080, 0.111, 0.0014, 1./6.3, 0.2/4,
	      0.7/5.4, 0.3/20, 0.7/5.4, 0.3/20, 1./4};
  // Initialize the population of each city.
  vector<double> popp(ncitta, 1e6 / ncitta);

//================ Perform multiple epidemic simulations =================
  for (int r = 0; r < nprove; ++r) {
    // Store weekly infection cases and compartment populations.
    vector<double> W;
    vector<Stati> S;
    // Run the epidemic simulation.
    double q = Simulazione(W, S, p, popp, m, rng);
    // Accumulate the epidemic duration.
    rsum += q;
    // Update the maximum number of simulated weeks.
    maxw = max(maxw, (int)W.size());
    // Accumulate weekly cases and compartment populations.
    for (size_t i = 0; i < W.size(); ++i) {
      mediaW[i] += W[i];
      sqW[i] += W[i] * W[i];
      mediaS[i].S += S[i].S;
      mediaS[i].E += S[i].E;
      mediaS[i].I += S[i].I;
      mediaS[i].H += S[i].H;
      mediaS[i].F += S[i].F;
      mediaS[i].R += S[i].R;
    }   
  }
//================== Calculate average weekly infections and uncertainties =======================
  // Create a histogram for the average weekly new infections.
  TH1D* h = new TH1D("h", "Nuovi casi settimanali; settimane; casi", maxw, 0, maxw);
  // Print the average population in each epidemic compartment.
  cout << "\nsetti\tS\tE\tI\tH\tF\tR\n";
  // Initialize the average epidemic peak.
  double picco = 0;
  for (int i = 0; i < maxw; ++i) {
    // Calculate the mean and standard deviation of weekly cases.
    mediaW[i] /= nprove;
    double sigma = sqrt(sqW[i] / nprove - mediaW[i] * mediaW[i]);
    // Calculate the average population in each compartment.
    mediaS[i].S /= nprove;
    mediaS[i].E /= nprove;
    mediaS[i].I /= nprove;
    mediaS[i].H /= nprove;
    mediaS[i].F /= nprove;
    mediaS[i].R /= nprove;
    // Fill the histogram with the mean cases and their uncertainties.
			h->SetBinContent(i+1, mediaW[i]);
			h->SetBinError(i+1, sigma);
   // Display the average compartment populations for each week.
			cout << i << "\t" << mediaS[i].S << "\t" << mediaS[i].E
			<< "\t" << mediaS[i].I << "\t" << mediaS[i].H << "\t" <<
			mediaS[i].F << "\t" << mediaS[i].R << "\n";
			// Update the maximum average number of weekly infections.
			picco = max(picco, mediaW[i]);
						
  }
  // Display the average epidemic peak and duration.
      cout << "\n picco medio dei nuovi casi settimanali =" << picco << " " << "infetti"
	   << endl;
    cout << "tempo medio di estenzione dell'epidemia = " << rsum / nprove << " " <<
      "giorni" << endl;
//=============== Polt weekly new infections ===============
    TCanvas* c = new TCanvas("c", "Epidemia", 1000, 700);
    h->SetLineColor(kBlue + 2);
    h->SetLineWidth(2);
    h->SetFillColor(kAzure - 9);
    h->SetFillStyle(3001);
    h->SetTitle("Nuovi casi settimanali;Settimane;Nuovi casi");
    h->Draw("E2");

//=============== Add epidemic information to the plot  ===============
    TPaveText* info = new TPaveText(0.40, 0.50, 0.65, 0.65, "NDC");
    info->SetFillColor(kWhite);
    info->SetFillStyle(1001);
    info->SetBorderSize(1);
    info->SetTextAlign(12);
    info->SetTextFont(42);
    info->SetTextSize(0.030);
    info->AddText(Form("Picco medio: %.2f infetti", picco));
    info->AddText(Form("Durata media: %.4f giorni", rsum/nprove));
    info->Draw();
    c->Update();

//=============== Save simulation results =============== 
    // Create output directory if it does not exist
    gSystem->mkdir("results", true);
    // Save the weekly infection histogram as PNG
    c->SaveAs("results/Nuovi_Casi_Settimanali.png"); 
    // Save ROOT objects
    TFile* output = new TFile("results/root_files", "RECREATE");
    
    h->Write();
    c->Write();
    output->Close();
    cout << "\nGrafici salvati nella cartella results/" << endl;

//======== Lognormal distributions for incubation and survival times ==========
    cout << "\n====lognormale degli agenti=====" << endl;
    // Simulate and analyze incubation and survival time distributions.
    LogNorEpidemia();
}

