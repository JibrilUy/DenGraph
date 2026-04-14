# DenGraph

This repository for shelter allocation has been developed with the use of a **Quantum Genetic Algorithm (QGA)**. It optimizes the distribution of resources in a disaster relief situation.

Since QGA uses **Qubits** rather than standard binary bits, it is able to search for solutions much more quickly and effectively than classical methods, while also allowing exploration of extremely large search spaces.

---

## 🚀 Important Features

- **Quantum-Inspired**  
  Superposition allows multiple solutions to be represented by a single chromosome.

- **CFLP Solver**  
  Specifically designed for solving the **Capacitated Facility Location Problem (CFLP)** (i.e., modeling shelters).

- **High Diversity**  
  QGA avoids *local optima*, where traditional algorithms often get stuck.

- **Benchmarked**  
  Includes a comparison between QGA and traditional **Genetic Algorithms (GA)** as part of the research.

---

## 🧠 How It Works

1. **Initialization**  
   The initial population consists of Qubits that represent all potential outcomes as a linear combination.

2. **Evaluating Solutions**  
   Each solution is evaluated based on strict capacity and resource constraints of the CFLP.

3. **Population Update (Quantum Rotational Gates)**  
   The algorithm uses quantum rotational gates to update the population, effectively steering the search toward better resource distribution.

---

## 📝 Authors

- Budaño, Gabriel C.
- Calma, Jon Bernard
- Panganiban, Jayve Jian
- Punzalan, Vince Adrian
- Valencia, Apollo Eildrick