#ifndef Epidemia_h
#define Epidemia_h

#include <vector>
#include <cmath>
#include <TRandom3.h>
#include "Nodo.h"
#include "Rete.h"
#include "Agente.h"



//========================= Differential equations =========================
void derivate(const std::vector<Stati>& X, std::vector<Stati>& dX, const params& p,
	      double t, const std::vector<double>& N, const std::vector<std::vector<double>>& m);

//========================= Simulations =====================================
double Simulazione(std::vector<double>& casisettimanali,
                   std::vector<Stati>& statisettimanali,
                   const params& p,
                   std::vector<double>& N,
                   const std::vector<std::vector<double>>& m,
                   TRandom3& rng);

#endif
