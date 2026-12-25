#ifndef Nodo_h
#define Nodo_h
#include<TRandom3.h>
#include <vector>
#include "Agente.h"

//----------------------------------------------------------------------
//This header file defines the Nodo class, which represents a city
//(node) in the epidemic network. It manages the population of agents
//within each city and provides methods to initialize and retrieve
//aggregated epidemiological states.
//----------------------------------------------------------------------

//=========================================================
// NODO CLASS
//=========================================================
// Represents a node (city) in the epidemic network.
// Each node contains a collection of agents representing
// the population living in that city.
class Nodo {
private:
  int fId;                     // Unique identifier of the city
  std::vector<Agente> fAgenti; // Population of agents in the city

public:
  // Default constructor: initializes a node with ID = 0.
  Nodo();
  
  // Parameterized constructor: initializes a node with a specified identifier.
  Nodo(int id);

  // Returns the unique identifier of the node (city).
  int GetId() const;

  // Creates the agents according to the number of
  // individuals in each epidemiological state.
  void CostruDaStati(const Stati& X);


//=====================================================
// AGGREGATION OF EPIDEMIOLOGICAL STATES
//=====================================================
// Counts the agents belonging to each epidemiological
// state and returns the aggregated population data.
  Stati GetAggreStati() const;
};
#endif
