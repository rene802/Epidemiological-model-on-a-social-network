#include<TRandom3.h>
#include <vector>
#include"Nodo.h"

//------------------------------------------------------------------------------------
// This script implements the nodo class, which represents a node (city).
// In the epidemic simulation, it manages the population of agent whitin each node,
// initializes individuals according to their epidemiological, states and calculates
// the distribution of the population across these states
//------------------------------------------------------------------------------------

//=========================================================
// DEFAULT CONSTRUCTOR
//=========================================================
// Initializes a node with ID = 0 and an empty population.
Nodo::Nodo() : fId(0), fAgenti() {}

//=========================================================
// PARAMETERIZED CONSTRUCTOR
//=========================================================
// Creates a node with a specified ID and an empty population.
Nodo::Nodo(int id) : fId(id), fAgenti() {}

//=========================================================
// GETTER METHOD
//=========================================================
// Returns the node's unique identifier.
int Nodo::GetId() const {return fId;}

//=========================================================
// POPULATION GENERATION FROM EPIDEMIOLOGICAL STATES
//=========================================================
// Creates the agents belonging to the node according to
// the number of individuals in each epidemiological state.
// Existing agents are removed before generating the new population.
// Each agent is assigned a unique ID within the node.

void Nodo::CostruDaStati(const Stati& X) {
    fAgenti.clear();
    int id = 0;
    for (int i = 0; i < (int)X.S; ++i) fAgenti.emplace_back(id++, S); // Create susceptible individuals.
    for (int i = 0; i < (int)X.E; ++i) fAgenti.emplace_back(id++, E); // Create exposed individuals.
    for (int i = 0; i < (int)X.I; ++i) fAgenti.emplace_back(id++, I); // Create infectious individuals.
    for (int i = 0; i < (int)X.H; ++i) fAgenti.emplace_back(id++, H); // Create hospitalized individuals.
    for (int i = 0; i < (int)X.F; ++i) fAgenti.emplace_back(id++, F); // Create deceased individuals.
    for (int i = 0; i < (int)X.R; ++i) fAgenti.emplace_back(id++, R); // Create recovered individuals.
}

//=========================================================
// AGGREGATION OF EPIDEMIOLOGICAL STATES
//=========================================================
// Counts the number of agents in each epidemiological state
// and returns the corresponding population distribution.

Stati Nodo::GetAggreStati() const {
    Stati X{0,0,0,0,0,0};
    // Loop over all agents in the node.
    for (const auto& a : fAgenti) {
      
      // Identify the agent's current epidemiological state
      // and increment the corresponding counter.
        switch (a.GetStati()) {
            case S: X.S++; break; // Susceptible
            case E: X.E++; break; // Exposed
            case I: X.I++; break; // Infectious
            case H: X.H++; break; // Hospitalized
            case F: X.F++; break; // Deceased
            case R: X.R++; break; // Recovered

        }
        }
    }
    return X;
}
