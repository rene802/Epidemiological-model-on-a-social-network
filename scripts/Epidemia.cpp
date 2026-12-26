#include<vector>
#include<cmath>
#include<TRandom3.h>
#include<algorithm>
#include"Nodo.h"
#include"Rete.h"
#include"Agente.h"
#include"Epidemia.h"
using namespace std;

//-----------------------------------------------------------------------------------------
// This script implements the epidemic simulation using the SEIHFR compartmental model.
// Computes the differential equations describing epidemic dynamics, population mobility
// between cities, and weekly infection statistics.
//-----------------------------------------------------------------------------------------

//========================= Differential equations =========================
// Computes the time derivatives of the epidemic compartments for each city.
void derivate(const vector<Stati>& X, vector<Stati>& dX, const params& p,
                     double t, const vector<double>& N, const vector<vector<double>>& m) {
    int n = X.size();
    // Time-dependent transmission probabilities.
    double pc = p.pc0 * exp(-p.k * t);
    double ph = p.ph0 * exp(-p.k * t);
    double pf = p.pf0 * exp(-p.k * t);

    // Compute the epidemic dynamics for each city.
    for (int i = 0; i < n; ++i) {
      // Calculate the total force of infection.
        double lambda = pc*X[i].I/N[i] + ph*X[i].H/N[i] + pf*X[i].F/N[i];

	// SEIHFR compartmental model equations.
        dX[i].S = -X[i].S * lambda;
        dX[i].E = X[i].S * lambda - p.alpha * X[i].E;
        dX[i].I = p.alpha * X[i].E - (p.beta1 + p.beta2 + p.beta3) * X[i].I;
        dX[i].H = p.beta1 * X[i].I - (p.gamma1 + p.gamma2) * X[i].H;
        dX[i].F = p.beta2 * X[i].I + p.gamma1 * X[i].H - p.eta * X[i].F;
        dX[i].R = p.beta3 * X[i].I + p.gamma2 * X[i].H + p.eta * X[i].F;
    }

    // Add population mobility between cities for susceptible and exposed individuals.
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (i != j) {
                dX[i].S += m[j][i] * X[j].S - m[i][j] * X[i].S;
                dX[i].E += m[j][i] * X[j].E - m[i][j] * X[i].E;
            }
}


//============ Epidemic simulation  ==============
// Simulates the epidemic evolution over time and records weekly statistics
 double Simulazione(vector<double>& casisettimanali,
			  vector<Stati>& statisettimanali,
			  const params& p, vector<double>& N,
			const vector<vector<double>>& m, TRandom3& rng) {
   // Simulation time parameters
  const double dt = 0.1;
  const double Tmax = 10000.0;
  int steps = Tmax/dt;
  int n = N.size();

  // Initialize the epidemic compartments for each city.
  vector<Stati> X(n), dX(n);
  vector<Nodo> Nodi;
  for (int i = 0; i < n; ++i) {
    X[i] = {N[i] - 10,0,10,0,0,0};
    dX[i] = {0,0,0,0,0,0};
    Nodi.emplace_back(i);
  }
  // Initialize weekly counters and simulation variables.
  double sett = 0.0, tsett = 0.0, tsil = 0.0, casitot = 0.0;
  
  // Main simulation loop.
  for (int k = 0; k < steps; ++k) {
    double t = k * dt;
    double nuovidet = 0.0;

    // Estimate the expected number of new infections in all cities.
    for (int i = 0; i < n; ++i) {
      double pc = p.pc0 * exp(-p.k*t);
      double ph = p.ph0 * exp(-p.k*t);
      double pf = p.pf0 * exp(-p.k*t);
      double lambda = pc * X[i].I / N[i] + ph * X[i].H / N[i] + pf * X[i].F / N[i];
      nuovidet += X[i].S * lambda * dt; 
    }

    // Generate the number of new infections using a Poisson distribution.
    int nuovi = rng.Poisson(max(0.0, nuovidet));

    // Update weekly and cumulative infection counters.
    sett += nuovi;
    casitot += nuovi;

    // Track the time elapsed since the last new infection.
    if (nuovi > 0) tsil = 0.0;
    else tsil += dt;
    tsett += dt;

    // Record weekly cases and epidemic statistics
    if (tsett >= 7.0) {
      casisettimanali.push_back(sett);
      // Initialize the total population statistics.
      Stati W{0,0,0,0,0,0};
      for (int i = 0; i < n; ++i) {
	// Update the state of each city node.
	Nodi[i].CostruDaStati(X[i]);
        // Aggregate compartment populations across all cities.
	W.S += X[i].S; W.E += X[i].E; W.I += X[i].I;
	W.H += X[i].H; W.F += X[i].F; W.R += X[i].R;
      }
      statisettimanali.push_back(W);
      // Reset weekly counters.
      sett = 0; tsett = 0;  
    }
    // Stop the simulation if no new infections occur for more than 60 days.
    if (tsil > 60.0 && t > 100.0) break;
    // Compute the derivatives of the epidemic compartments.
    derivate(X, dX, p, t, N, m);
    // Update the compartment populations using the Euler method.
    for (int i = 0; i < n; ++i) {
      X[i].S = max(0.0, X[i].S + dt * dX[i].S);
      X[i].E = max(0.0, X[i].E + dt * dX[i].E);
      X[i].I = max(0.0, X[i].I + dt * dX[i].I);
      X[i].H = max(0.0, X[i].H + dt * dX[i].H);
      X[i].F = max(0.0, X[i].F + dt * dX[i].F);
      X[i].R = max(0.0, X[i].R + dt * dX[i].R);
    } 
  }
  // Return the average cumulative number of infections per 10 individuals per city.
  return casitot / (10.0 * n);
}

