//-----------------------------------------------------------------------------------------
//functions to compute standard deviation of a lognormal distribution and the logarithmic
// mean of a lognormal distribution
//-----------------------------------------------------------------------------------------

#ifndef LogNormalEpidemia_h
#define LogNormalEpidemia_h
#include<vector>
#include<iostream>
#include "Agente.h"

double ComputaSigmaLogNormale(double xmin, double xmax);
double ComputaMuLogNormale(double media, double sigma);
void LogNorEpidemia();

#endif
