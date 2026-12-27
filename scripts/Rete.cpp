//-------------------------------------------------------------------------
// This script implements the Rete class, which constructs and manages
// a spatial network of cities. It calculates distances between cities,
// defines mobility connections and normalizes mobility flows. It also
// saves network information in a ROOT TTree and provides visualizations
// of the spatial network and the exponential relationship between
// mobility flow and distance.
//-------------------------------------------------------------------------

#include <algorithm>
#include <TRandom3.h>
#include <iostream>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLine.h>
#include <TLegend.h>
#include "Rete.h"

using namespace std;

Rete::Rete(double T0_, double d0_) : T0(T0_), d0(d0_) {}
double Rete::Distanza(const Citta& a, const Citta& b) const {
  double dx = a.x - b.x;
  double dy = a.y - b.y;
  return sqrt(dx*dx + dy*dy);
}

void Rete::AggCitta(int id, double x, double y, int pop) {
  Cittas.push_back({id, x, y, pop});
  Adiacenza.emplace_back();
}

void Rete::CostruRete() {
  int N = Cittas.size();
  m.assign(N, vector<double>(N, 0.0));                       // initialization of matrice m_ij
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < N; ++j) {
      if (i == j) continue;
      double dij = Distanza(Cittas[i], Cittas[j]);
      double Tij = T0 * exp(-dij / d0);
      int to = j;
      if (Tij > 0.05) Adiacenza[i].push_back({to, Tij});     // 0.05 is the threshold from which the decision to bind or not two cities is activated
    }
  }
  //normalization: m_ij = Tij / sum_k T_ik
  for (int i = 0; i < N; ++i) {
    double somma = 0.0;
    for (auto& l : Adiacenza[i])
      somma += l.Tij;
    if (somma > 0) {
      for (auto& l : Adiacenza[i])
	m[i][l.to] = l.Tij / somma;
    }
  }
}

void Rete::SalvaTTree(const char* nomefile) {
  TFile *f = new TFile(nomefile, "RECREATE");
  TTree *tree = new TTree("Collegs", "Collegs Rete");
  int Citta_i, Citta_j;     //  origine city and destination city for the mobility of the population.
  double T;                 // population flows
  tree->Branch("Citta_i", &Citta_i, "Citta_i/I");
  tree->Branch("Citta_j", &Citta_j, "Citta_j/I");
  tree->Branch("T", &T, "T/D");

  for (size_t i = 0; i < Adiacenza.size(); ++i) {
    Citta_i = Cittas[i].id;
    for (const auto& Colleg : Adiacenza[i]) {
      Citta_j = Cittas[Colleg.to].id;
      T = Colleg.Tij;
      tree->Fill();
    }
  }
  tree->Write();
  f->Close();
  TFile *f2 = TFile::Open(nomefile);
  TTree *Collegs =(TTree*)f2->Get("Collegs");
  cout << "primi valori del TTree :\n";
  Collegs->Scan("*", "", "", Collegs->GetEntries());
  f2->Close(); 
}

void Rete::GeneraRete() {
    int N = Cittas.size();
    vector<double> incoming(N, 0.0);
    
    // Calculate incoming mobility flows for each city.
    for (size_t i = 0; i < Adiacenza.size(); ++i) {
        for (auto& l : Adiacenza[i]) {
            incoming[l.to] += l.Tij;
        }
    }
    double maxF = *max_element(incoming.begin(), incoming.end());

    // Create the network canvas.
    TCanvas *c = new TCanvas("cRete", "Spatial Epidemic Network", 1000, 700);

    // Create and configure the graph representing cities.
    TGraph *g = new TGraph(N);

    for (int i = 0; i < N; ++i) {
        g->SetPoint(i, Cittas[i].x, Cittas[i].y);
        g->SetMarkerSize(0.5 + 2.0 * incoming[i] / maxF);}

    g->SetMarkerStyle(20);
    g->SetMarkerColor(kRed);
    g->SetTitle("Spatial Network;X coordinate;Y coordinate");
    g->Draw("AP");

    // Draw connections between cities.
    for (size_t i = 0; i < Adiacenza.size(); ++i) {
        for (auto& l : Adiacenza[i]) {
            TLine *line = new TLine(
                Cittas[i].x,
                Cittas[i].y,
                Cittas[l.to].x,
                Cittas[l.to].y
            );
            line->SetLineColor(kBlue);
            line->SetLineWidth(1);
            line->Draw();
        }
    }
    // Create legend.
    TLegend* legend = new TLegend(0.65, 0.72, 0.90, 0.90);
    legend->AddEntry(g, "Cities (Nodes)", "p");
    TLine* edgeLegend = new TLine(0, 0, 1, 0);
    edgeLegend->SetLineColor(kBlue);
    edgeLegend->SetLineWidth(2);

    legend->AddEntry(edgeLegend, "Connections (Edges)", "l");
    legend->SetBorderSize(1);
    legend->SetFillColor(kWhite);
    legend->SetTextSize(0.025);
    legend->Draw();
    c->Update();
}

void Rete::GeneraFlussoProfilFit() {
  vector<double> dist, flusso;
  for (size_t i = 0; i < Adiacenza.size(); ++i)
    for (auto& l : Adiacenza[i]) {
      dist.push_back(Distanza(Cittas[i], Cittas[l.to]));
      flusso.push_back(l.Tij);
    }
  double maxD = *max_element(dist.begin(), dist.end());
  TProfile *prof = new TProfile("proflusso", "flusso medio vs distanza;distanza;flusso medio",25,0,maxD,0, *max_element(flusso.begin(), flusso.end()));
  for (size_t i = 0; i < dist.size(); ++i)
    prof->Fill(dist[i], flusso[i]);
  TF1 *fitfunz = new TF1("fitfunz", "[0]*exp(-x/[1])", 0, maxD);
  fitfunz->SetParameters(T0, d0);
  TCanvas *c = new TCanvas("cProf", "flusso medio e fit exponenziale", 800,600);
  prof->Draw("HIST");
  prof->Fit(fitfunz, "R");
  fitfunz->SetLineColor(kRed);
  fitfunz->Draw("same");
  c->Update();

  cout << "\nfit sul profilo :\n";
  cout << "T0 = " << fitfunz->GetParameter(0)
       << ", d0 ="<< fitfunz->GetParameter(1) << endl; 
}
