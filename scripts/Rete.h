#ifndef Rete_h
#define Rete_h

#include <vector>
#include <cmath>
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLine.h>
#include <TProfile.h>
#include <TF1.h>
#include <iostream>

//=======================================
// City data structure
//=======================================
struct Citta {
  int id; // City identifier
  double x, y; // Geographical coordinates of the city
  int pop; // City population
};

//=========================================================
// Structure representing connections between cities
//=========================================================
struct Colleg {
  int to; // Index of the destination city
  double Tij; // Population flow from city i to city j
};

//===============
// Network class
//===============
class Rete {
public:
  Rete(double T0_, double d0_);

  void AggCitta(int id, double x, double y, int pop); // Adds a new city to the network
  void CostruRete(); // Builds the network of the cities
  void SalvaTTree(const char* nomefile = "Rete.root"); // Saves the network data in a ROOT TTree
  void GeneraRete(); // Generate and visualizes the city
  void GeneraFlussoProfilFit(); // Generate and visualizes population flows and their fit
  const std::vector<std::vector<double>>& GetMatriceMobilita() const {return m;} // Returns the normalized population
~Rete() {} //Destructor  

private:
  std::vector<Citta> Cittas; // vector containing the city data (id,x,y,population)
  std::vector<std::vector<Colleg>> Adiacenza; // Adjacency list storing connections between cities and their population flows(to, T)
  std::vector<std::vector<double>> m; // Normalized population mobility matrix
  double T0; // Maximum population flow between nearby cities
  double d0; // Characteristic average distance between cities
  double Distanza(const Citta& a, const Citta& b) const; // Calculates the distance between two cities
};
#endif
