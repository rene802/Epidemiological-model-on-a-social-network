//-------------------------------------------------------------------------------------------------------------
//This script defines the agent class, which represents an individual agent in an epidemiological simulation.
//It also defines the parameters and possible health states used to model the evolution of a disease.
//-------------------------------------------------------------------------------------------------------------

#ifndef AGENT_H
#define AGENT_H
#include<TRandom3.h>
#include <vector>
#include <cmath>

//==========parametri=========
struct params {
  double pc0, ph0, pf0;        // Initial probabilities of different health-related outcomes
  double k;                    // Model parameter controlling disease dynamics
  double alpha;                // Model parameter 
  double beta1, beta2, beta3;  // Transmission or transition rate parameters
  double gamma1, gamma2;       // Recovery or transition rate parameters
  double eta;                  // Additional model parameter
};

//------------------------------------------------------------------------
// Enumeration defining the possible health states of an individual:
// S = Susceptible, E = Exposed, I = Infected,
// H = Hospitalized, F = Fatal, R = Recovered.
//------------------------------------------------------------------------
//===============possibili stati di salute===============
enum StatiSalute {S, E, I, H, F, R};

//---------------------------------------------------------------------------
// Class representing an individual agent in the epidemiological simulation.
//---------------------------------------------------------------------------
//===============stati aggregati===============
struct Stati {double S, E, I, H, F, R;};

//===============classe agente==============
class Agente {
private:
  int fId;                      // Unique identifier assigned to the agent
  StatiSalute fStati;           // Current health state of the agent
  double tIncub;                // Incubation time
  double tSopra;                // Survival time
  

 public:
  // Default constructor.
  // Initializes an agent with default values.
  Agente();
  // Constructor initializing an agent with a specific ID and health state.
  Agente(int id, StatiSalute Stato);
  
  // Constructor initializing an agent with random incubation and survival times.
  // TRandom3 is used to generate random values based on the specified
  // means and standard deviations.
  Agente(TRandom3& rng, double muIncub, double sigmaIncub,
	 double muSopra, double sigmaSopra);
  
  // Changes the current health state of the agent.
  void SetStati(StatiSalute Stato);

  // Returns the agent's unique identifier.
  int GetId() const;
  
  // Returns the agent's current health state.
  StatiSalute GetStati() const;

  // Returns the incubation time.
  double GetIncub() const;
  
  // Returns the survival time.
  double GetSopra() const;
  
  // Destructor.
  // Releases resources when the agent object is destroyed.
~Agente() {} //distruttore
};
#endif
