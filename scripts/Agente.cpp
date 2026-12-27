#include<TRandom3.h>
#include <cmath>
#include <vector>
#include"Agente.h"
using namespace std;

Agente::Agente(): fId(0), fStati(S), tIncub(0.0), tSopra(0.0) {}
Agente::Agente(int id, StatiSalute Stato): fId(id), fStati(Stato),tIncub(0.0), tSopra(0.0) {}

Agente::Agente(TRandom3& rng, double muIncub, double sigmaIncub,
	       double muSopra, double sigmaSopra): fId(0), fStati(S)  {
    // legge lognormale via Gauss esponenziale
    tIncub = exp(rng.Gaus(muIncub, sigmaIncub));
    tSopra = exp(rng.Gaus(muSopra, sigmaSopra));
  }
int Agente::GetId() const {return fId;}
StatiSalute Agente::GetStati() const {return fStati;}

double Agente::GetIncub() const {return tIncub;}
double Agente::GetSopra() const {return tSopra;}

void Agente::SetStati(StatiSalute Stato) {fStati = Stato;}


