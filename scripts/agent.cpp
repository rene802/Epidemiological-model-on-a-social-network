#include<TRandom3.h>
#include <cmath>
#include <vector>
#include"Agente.h"
using namespace std;

//-----------------------------------------------------------------------------------------
// This script implements the agent class which represents an individual. 
// In the epidemic simulation, it manages each agent's epidemiological,state
// and generates incubation and survival times using log-normal, it also 
// provides getter and setter methods to access. Finally, update the agent's attributes.
//-----------------------------------------------------------------------------------------

//=========================================================
// DEFAULT CONSTRUCTOR
//=========================================================
//---------------------------------------------------------
// Initializes an agent with:
// - ID = 0
// - Epidemiological state = S (Susceptible)
// - Incubation time = 0
// - Survival time after symptom onset = 0
//----------------------------------------------------------
Agente::Agente(): fId(0), fStati(S), tIncub(0.0), tSopra(0.0) {}

// =========================================================
// PARAMETERIZED CONSTRUCTOR
// =========================================================
//-------------------------------------------------------------------
// Creates an agent with a specified ID and epidemiological state.
// The incubation and survival times are initially set to zero.
//-------------------------------------------------------------------
Agente::Agente(int id, StatiSalute Stato): fId(id), fStati(Stato),tIncub(0.0), tSopra(0.0) {}

// ============================================================
// STOCHASTIC CONSTRUCTOR
// ============================================================
//----------------------------------------------------------------
// Generates the incubation period and survival time using
// log-normal distributions.
// A log-normal random variable is obtained by exponentiating
// a Gaussian random variable:
// X = exp(Y), where Y ~ Gaussian(mu, sigma)
// TRandom3 is ROOT's random number generator.
// Parameters:
// - rng: random number generator
// - muIncub: Gaussian mean for the incubation period
// - sigmaIncub: Gaussian standard deviation for incubation
// - muSopra: Gaussian mean for survival time
// - sigmaSopra: Gaussian standard deviation for survival time
//----------------------------------------------------------------

Agente::Agente(TRandom3& rng, double muIncub, double sigmaIncub,
	       double muSopra, double sigmaSopra): fId(0), fStati(S)  {
  // Generate incubation and survival times according to log-normal distributions.
    tIncub = exp(rng.Gaus(muIncub, sigmaIncub));
    tSopra = exp(rng.Gaus(muSopra, sigmaSopra));
  }

// ============================================================
// GETTER METHODS
// ============================================================
// Return the agent's attributes without modifying them.

int Agente::GetId() const {return fId;}
StatiSalute Agente::GetStati() const {return fStati;}

double Agente::GetIncub() const {return tIncub;}
double Agente::GetSopra() const {return tSopra;}

// ============================================================
// SETTER METHOD
// ============================================================
// Updates the epidemiological state of the agent.

void Agente::SetStati(StatiSalute Stato) {fStati = Stato;}


