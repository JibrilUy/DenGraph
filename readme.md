# Dengraph: Optimization of Thermal Fogging Intervals in
Barangay Hotspots

DenGraph is a mathematical modeling framework designed to optimize the timing and frequency of thermal fogging smoking operations. Tailored for the ecological conditions of Barangay Iba, Hagonoy, it utilizes Impulsive Differential Equations (IDE) to suppress mosquito populations while minimizing resource wastage.

Unlike reactive methods that begin after a case is detected, DenGraph uses numerical simulations to identify the precise "sweet spot" for interventions, preventing the larval reservoir from replenishing the adult population.

---

## 🚀 Important Features

- **Impulsive Control Logic**  
  Models thermal fogging as a discrete "shock" to the system rather than a continuous force, accurately reflecting real-world LGU operations..

- **Stage-Structured Dynamics**  
Splits the mosquito life cycle into Larvae (L) and Adults (A) to account for the "Bounce-Back Effect.

- **Barangay-Specific Calibration**
Configured for the high-density, riverside geography of Barangay Iba, Hagonoy, utilizing local carrying capacity (K) estimates.

- **Objective Optimization**  
 Balances the trade-off between public health safety (Adult suppression) and operational costs (insecticide/fuel budget).

---

## 🧠 How It Works

1. **Biological Initialization**  
The model starts with the baseline mosquito population density of Barangay Iba, accounting for the hidden larval reservoir in stagnant water.
2. **Temporal Simulation (The "Sawtooth" Model)**  
Using a Python-based numerical solver, the algorithm simulates 60 days of population growth punctuated by fogging events.
3. **Interval Optimization**  
The system tests various intervals (e.g., 7-day vs. 10-day vs. 14-day) to find the interval that minimizes the Area Under the Curve (AUC) without exceeding the local government budget.
4. **Penalty & Thresholding**  
A penalty function is applied to any schedule that allows the mosquito population to cross the "Outbreak Threshold," ensuring only safe and feasible schedules are recommended.
---

## 📝 Authors

- Budaño, Gabriel C.
- Calma, Jon Bernard
- Panganiban, Jayve Jian
- Punzalan, Vince Adrian
- Valencia, Apollo Eildrick
