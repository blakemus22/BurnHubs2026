# BurnHubs2026 - Infectious Disease Modeling 2026
This project looks at the paper "Temporal contact patterns and the implications for predicting superspreaders and planning of targeted outbreak control" by Rachael Pung et al.(2024). We implement dynamic contact networks to better understand how this concept changes the spread of an infection through a community. 

The goal with this project is twofold:
1. Learn about how a dynamic contact network is structured. How does the structure change in different settings, and how do we quantify a network that changes over time?

2. Simulate the spread of an epidemic in a network. We use a dataset from a Copenhagen university here (Sapiezynski et al., 2019). We simulate an outbreak on this 28-day study and compare to how an epidemic would spread in a similar static network. 

We use a stochastic SIR model with time steps of one day to simulate the spread of the infection. We assume that the probability of infection is monotonically related to the amount of time spent with an infected person during the day. From each simulation, we can glean important characteristics, such as final epidemic size and R_effective.
