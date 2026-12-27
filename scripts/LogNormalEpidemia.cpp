//----------------------------------------------------------------------------------------
// This script simulates incubation and survival times using lognormal distributions.
// Generates a large population of agents, fits the resulting distributions and saves the
// the corresponding histograms.
//----------------------------------------------------------------------------------------

#include"LogNormalEpidemia.h"
#include <TSystem.h>
#include <TFile.h>

#include<TRandom3.h>
#include<TH1D.h>
#include<TF1.h>
#include<TCanvas.h>
#include<TStyle.h>
#include<vector>
#include<cmath>
#include<iostream>
#include"Agente.h"

using namespace std;


//==============================================================
// Computes the standard deviation of a lognormal distribution
// from its minimum and maximum observed values.
//==============================================================
double ComputaSigmaLogNormale(double xmin, double xmax) {
  // Formula : (ln xmax - ln xmin) / (2 * sqrt(2) * erf^-1(pmax - pmin))
  // Approximation: erf^-1(0.998) ≈ 2.326
  double z = 2.326; // Approximation: erf^-1 per 0.001 e 0.999
  return (log(xmax) - log(xmin)) / (2 * z);
}

//================================================================
// Computes the logarithmic mean (mu) of a lognormal distribution.
//================================================================
double ComputaMuLogNormale(double media, double sigma) {
  // Formula: mu = ln(media) - sigma^2 / 2
  return log(media) - 0.5 * sigma * sigma;
}

//==============================================================
// Main function: Lognormal Epidemic Simulation
//==============================================================
void LogNorEpidemia() {
  // Configure ROOT fit statistics display.
  gStyle->SetOptFit(1111);
  // Initialize the random number generator with a fixed seed.
  TRandom3 rng(12345);
  // Define the number of agents in the simulated population.
  const int Nagen = 1e6;

//============================================================
// Observed epidemiological data
//============================================================
  // Minimum, maximum and mean incubation period (in days).
  double xminIncub = 2.0, xmaxIncub = 21.0, mediaIncub = 6.0;
  // Minimum, maximum and mean survival time after symptom onset (in days).
  double xminSopra = 3.0, xmaxSopra = 11.0, mediaSopra = 5.0;

//============================================================
// Compute lognormal distribution parameters
//============================================================
  double sigmaIncub = ComputaSigmaLogNormale(xminIncub, xmaxIncub);
  double sigmaSopra = ComputaSigmaLogNormale(xminSopra, xmaxSopra);
  double muIncub    = ComputaMuLogNormale(mediaIncub, sigmaIncub);
  double muSopra    = ComputaMuLogNormale(mediaSopra, sigmaSopra);

  // Display the calculated lognormal parameters.
  cout << "parametri lognormali : \n";
  cout << "Incubazione : mu = " << muIncub << "sigma =" << sigmaIncub << endl;
  cout << "Sopravvivenza : mu = " << muSopra << "sigma =" << sigmaSopra << endl;

//============================================================
// Create histograms for the simulated distributions
//============================================================
  TH1D* hIncub = new TH1D("hIncub", "periodo di incubazione; giorni; N", 100, 0, 25);
  TH1D* hSopra = new TH1D("hSopra", "tempo di sopravvivenza dai sintomi; giorni; N", 100, 0, 15);

//============================================================
// Generate the simulated population of agents
//============================================================
  vector<Agente> popolazione;
  popolazione.reserve(Nagen);
  for (int i = 0; i < Nagen; ++i) {
    // Generate an agent with lognormally distributed incubation and survival times.
    Agente a(rng, muIncub, sigmaIncub, muSopra, sigmaSopra);
    popolazione.push_back(a);
    // Fill the histograms with the generated values.
    hIncub->Fill(a.GetIncub());
    hSopra->Fill(a.GetSopra());
  }

//============================================================
// Define lognormal functions for histogram fitting
//============================================================
  
  TF1* fIncub = new TF1("fIncub", "[0] / (x*[2]*sqrt(2*TMath::Pi()))*exp(-0.5*pow((log(x) - [1])/[2],2))",
			0.1, 25);
  fIncub->SetParameters(Nagen, muIncub, sigmaIncub);
  TF1* fSopra = new TF1("fSopra", "[0] / (x*[2]*sqrt(2*TMath::Pi()))*exp(-0.5*pow((log(x) - [1])/[2],2))",
			0.1, 15);
  fSopra->SetParameters(Nagen, muSopra, sigmaSopra);

//============================================================
// Draw and save the histograms and their fits
//============================================================
// Create output directory
gSystem->mkdir("results", true);

// Incubation period
TCanvas* c1 = new TCanvas("c1", "Incubazione", 800, 600);

hIncub->SetLineColor(kBlue + 2);
hIncub->SetLineWidth(2);
hIncub->Fit(fIncub, "R");
hIncub->Draw("E");
c1->Update();

// Save incubation plots
c1->SaveAs("results/periodo_incubazione.png");
c1->SaveAs("results/periodo_incubazione.pdf");

// Survival period
TCanvas* c2 = new TCanvas("c2", "sopravvivenza", 800, 600);

hSopra->SetLineColor(kRed + 1);
hSopra->SetLineWidth(2);
hSopra->Fit(fSopra, "R");
hSopra->Draw("E");
c2->Update();

// Save survival plots
c2->SaveAs("results/tempo_sopravvivenza.png");
c2->SaveAs("results/Tempo_Sopravvivenza.pdf");

cout << "\nGrafici salvati nella cartella results/" << endl;

//===========results display============
  cout << "\n===risultati Fit===\n";
  cout << "incubazione : mu = " << muIncub <<" "<< "sigma =" << sigmaIncub << endl;
  cout << "sopravvivenza : mu = " << muSopra <<" "<< "sigma =" << sigmaSopra << endl; 
}
