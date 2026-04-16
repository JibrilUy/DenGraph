import numpy as np
from scipy.integrate import odeint
import math
import random
# ═══════════════════════════════════════════════════════════════════════════════
# Model Parameters
# ═══════════════════════════════════════════════════════════════════════════════
 
# --- Biological Parameters ---
r   = 3.0    # Reproduction rate (eggs laid per adult female per day), tropical humidity estimate
K   = 51100.0  # Carrying capacity 
mL  = 0.50    # Natural larval mortality rate per day
mA  = 0.40    # Natural adult mortality rate per day
v   = 0.14    # Maturation rate: larvae -> adults (per day), ~7-day larval stage
 
# --- Fogging Parameters ---
eps = random.uniform(0.80, 0.95)    # Fogging efficiency (ε): fraction of adults killed per session based on DOH data(85%)
 
# --- Simulation Parameters ---
T          = 60       # Simulation period (days) — peak rainy/dengue season
threshold     = 2044.0   # Outbreak threshold: adult population that triggers dengue risk
L0         = 400.0   # Initial larval population
A0         = 200.0    # Initial adult population
 
# --- Cost Parameters ---
costPerSession  = 5000.0   # Operational cost per fogging session (PHP: fuel + chemical + labor)
w1         = 0.75      # Weight for public health (AUC / mosquito-days)
w2         = 0.25      # Weight for operational efficiency (budget)
lambda_pen = 1e6       # Penalty coefficient for exceeding outbreak threshold
 
# --- Intervals ---
intervals  = [3, 5, 7, 10, 14, 21]   #choosen fogging intervals (days)
 
# ═══════════════════════════════════════════════════════════════════════════════
# ODE SYSTEM — Phase Between Fogging Events
# ═══════════════════════════════════════════════════════════════════════════════
 
def mosquito_ode(y, t, r, K, mL, mA, v):
    """
    Stage-structured ODE model (Yang & Ferreira, 2008).
 
    dL/dt = r*A*(1 - L/K) - (mL + v)*L   Logistic larval growth
    dA/dt = v*L - mA*A                   Adult emergence from larvae
    """
    L, A = y
    L    = max(L, 0.0)   
    A    = max(A, 0.0)
 
    dL_dt = r * A * (1.0 - L / K) - (mL + v) * L
    dA_dt = v * L - mA * A
    return [dL_dt, dA_dt]
 
 
# ═══════════════════════════════════════════════════════════════════════════════
# IMPULSIVE SIMULATION
# ═══════════════════════════════════════════════════════════════════════════════
 
def run_simulation(interval, verbose=False):
    """
    Run the IDE model for a given fogging interval.
 
    The simulation splits the T-day window into inter-fogging phases.
    At each fogging time t_k, the jump condition is applied:
        A(t_k+) = A(t_k-) * (1 - ε)
 
    Returns
    -------
    t_all   : time array (days)
    L_all   : larval population over time
    A_all   : adult population over time
    n_fogs  : total number of fogging events
    fogging_times : list of days when fogging occurred
    """
    t_all          = []
    L_all          = []
    A_all          = []
    fogging_times  = []
 
    L_curr, A_curr = L0, A0
    t_curr         = 0.0
    n_fogs         = 0
    pts_per_day    = 10   
 
    while t_curr < T:
        t_next = min(t_curr + interval, T)
        t_seg  = np.linspace(t_curr, t_next,
                             int((t_next - t_curr) * pts_per_day) + 2)
 
        sol = odeint(mosquito_ode, [L_curr, A_curr], t_seg,
                     args=(r, K, mL, mA, v))
 
        t_all.extend(t_seg.tolist())
        L_all.extend(sol[:, 0].tolist())
        A_all.extend(sol[:, 1].tolist())
 
        L_curr = max(sol[-1, 0], 0.0)
        A_curr = max(sol[-1, 1], 0.0)
 
        if t_next < T:
            A_curr = A_curr * (1.0 - eps)   # A(t+) = A(t-) * (1 - ε)
            n_fogs += 1
            fogging_times.append(t_next)
            if verbose:
                print(f"Fogging at day {t_next:.0f}: "
                      f"A reduced to {A_curr:.1f}")
 
        t_curr = t_next
 
    return (np.array(t_all), np.array(L_all),
            np.array(A_all), n_fogs, fogging_times)
 
 
# ═══════════════════════════════════════════════════════════════════════════════
# OBJECTIVE FUNCTION
# ═══════════════════════════════════════════════════════════════════════════════
 
def objective(t_all, A_all, n_fogs):
    """
    J = w1 * AUC(A) + w2 * (n * C) + Penalty
 
    AUC   = ∫₀ᵀ A(t) dt  [mosquito-days / exposure risk]
    n*C   = total operational cost
    Penalty = λ * Σ max(0, A(t) - threshold)  [outbreak violation]
    """
    # Trapezoidal AUC
    auc = np.trapezoid(A_all, t_all)
 
    # Operational cost
    op_cost = n_fogs * costPerSession
 
    # Penalty for crossing outbreak threshold
    violations = np.maximum(0.0, A_all - threshold)
    penalty    = lambda_pen * np.trapezoid(violations, t_all)
 
    J = w1 * auc + w2 * op_cost + penalty
    return J, auc, op_cost, penalty
 
 
# ═══════════════════════════════════════════════════════════════════════════════
# PARAMETRIC SWEEP
# ═══════════════════════════════════════════════════════════════════════════════
 
def run_sweep():
    results = {}
 
    print("=" * 72)
    print("  DENGRAPH — Optimization of Thermal Fogging Intervals in Barangay Hotspots")
    print("  Barangay Iba, Hagonoy | IDE + Grid Search Algorithm")
    print("=" * 72)
    print(f"\n  Parameters:")
    print(f"    Simulation period     : {T} days")
    print(f"    Initial larvae (L₀)  : {L0:.0f}")
    print(f"    Initial adults (A₀)  : {A0:.0f}")
    print(f"    Carrying capacity (K): {K:.0f}")
    print(f"    Maturation rate (v)  : {v:.2f}/day  (~{1/v:.0f}-day larval stage)")
    print(f"    Reproduction rate (r): {r:.1f} eggs/adult/day")
    print(f"    Fogging efficiency (ε): {eps*100:.0f}%")
    print(f"    Outbreak threshold   : {threshold:.0f} adults")
    print(f"    Cost per session     : PHP {costPerSession:,.0f}")
    print(f"    Penalty coefficient  : λ = {lambda_pen:.0e}")
    print(f"    Weights              : w₁ = {w1}, w₂ = {w2}")
    print(f"\n  Candidate intervals: {intervals} days\n")
 
    print(f"  {'Interval':>10} | {'Sessions':>8} | {'Mean Adult':>10} | "
          f"{'Peak Adult':>10} | {'AUC':>12} | {'Cost (PHP)':>12} | "
          f"{'Penalty':>12} | {'J (Score)':>14} | {'Feasible':>8}")
    print("  " + "─" * 104)
 
    for ivl in intervals:
        t_all, L_all, A_all, n_fogs, fog_times = run_simulation(ivl)
        J, auc, op_cost, penalty               = objective(t_all, A_all, n_fogs)
 
        mean_A   = float(np.mean(A_all))
        peak_A   = float(np.max(A_all))
        feasible = peak_A <= threshold
 
        results[ivl] = {
            "t":        t_all,
            "L":        L_all,
            "A":        A_all,
            "n_fogs":   n_fogs,
            "fog_times":fog_times,
            "mean_A":   mean_A,
            "peak_A":   peak_A,
            "auc":      auc,
            "op_cost":  op_cost,
            "penalty":  penalty,
            "J":        J,
            "feasible": feasible,
        }
 
        flag = "YES" if feasible else "NO"
        print(f"  {ivl:>8}d | {n_fogs:>8} | {mean_A:>10.1f} | "
              f"{peak_A:>10.1f} | {auc:>12.1f} | {op_cost:>12,.0f} | "
              f"{penalty:>12.1f} | {J:>14.1f} | {flag:>8}")
 
    return results
 
 
# ═══════════════════════════════════════════════════════════════════════════════
# SENSITIVITY ANALYSIS — Carrying Capacity (Section 4.4)
# ═══════════════════════════════════════════════════════════════════════════════
 
def sensitivity_analysis(best_interval):
    global K
 
    print(f"\n\n{'='*72}")
    print(f"  SENSITIVITY ANALYSIS — Carrying Capacity (K)")
    print(f"  (Reflects Barangay Iba's proximity to Hagonoy River)")
    print(f"{'='*72}")
 
    scenarios = {
        "Low-K (dry area)":      K * 0.5,
        "Baseline (Brgy. Iba)":  K,
        "High-K (riverside)":    K * 2.0,
    }
 
    print(f"\n  Using optimal interval: {best_interval} days\n")
    print(f"  {'Scenario':>22} | {'K Value':>8} | {'Peak Adult':>10} | "
          f"{'Mean Adult':>10} | {'Sessions':>8} | {'Feasible':>8}")
    print("  " + "─" * 74)
 
    for label, k_val in scenarios.items():
        K = k_val
        t_all, _, A_all, n_fogs, _ = run_simulation(best_interval)
        peak_A   = float(np.max(A_all))
        mean_A   = float(np.mean(A_all))
        feasible = "YES" if peak_A <= threshold else "NO"
        print(f"  {label:>22} | {k_val:>8.0f} | {peak_A:>10.1f} | "
              f"{mean_A:>10.1f} | {n_fogs:>8} | {feasible:>8}")
 
    K = 5000.0   # reset to baseline
 
 
# ═══════════════════════════════════════════════════════════════════════════════
# SUMMARY REPORT
# ═══════════════════════════════════════════════════════════════════════════════
 
def print_summary(results):
    print(f"\n\n{'='*72}")
    print(f"  RESULTS SUMMARY")
    print(f"{'='*72}")
 
    # Find optimal (lowest J)
    optimal_ivl = min(results, key=lambda i: results[i]["J"])
    r_opt       = results[optimal_ivl]
 
    print(f"\n  OPTIMAL FOGGING INTERVAL : {optimal_ivl} days")
    print(f"  ─────────────────────────────────────────────")
    print(f"  Total sessions (60 days) : {r_opt['n_fogs']}")
    print(f"  Mean adult population    : {r_opt['mean_A']:.1f}")
    print(f"  Peak adult population    : {r_opt['peak_A']:.1f}")
    print(f"  Outbreak threshold       : {threshold:.0f}  "
          f"({'BELOW — SAFE' if r_opt['feasible'] else 'EXCEEDED — RISK'})")
    print(f"  AUC (mosquito-days)      : {r_opt['auc']:.1f}")
    print(f"  Operational cost (PHP)   : {r_opt['op_cost']:,.0f}")
    print(f"  Objective score J        : {r_opt['J']:.1f}")
 
    # Point of diminishing returns
    print(f"\n  POINT OF DIMINISHING RETURNS")
    print(f"  ─────────────────────────────────────────────")
    sorted_ivl = sorted(intervals)
    for idx in range(len(sorted_ivl) - 1):
        i1, i2 = sorted_ivl[idx], sorted_ivl[idx + 1]
        if i1 not in results or i2 not in results:
            continue
        pop_change  = (results[i2]["mean_A"] - results[i1]["mean_A"]) / results[i1]["mean_A"] * 100
        cost_change = (results[i1]["n_fogs"] - results[i2]["n_fogs"]) / results[i1]["n_fogs"] * 100
        print(f"  {i1:>2}d → {i2:>2}d : pop change {pop_change:>+7.1f}%  |  "
              f"sessions saved {cost_change:>+5.1f}%")
 
    # Feasibility summary
    print(f"\n  FEASIBILITY (peak < {threshold:.0f} adults)")
    print(f"  ─────────────────────────────────────────────")
    for ivl in sorted_ivl:
        if ivl not in results:
            continue
        flag = "FEASIBLE" if results[ivl]["feasible"] else "INFEASIBLE — risk of outbreak"
        print(f"  {ivl:>2}d interval : {results[ivl]['peak_A']:>7.0f} peak adults  → {flag}")
 
    # No-control baseline
    print(f"\n  NO-CONTROL BASELINE (0 fogging events)")
    print(f"  ─────────────────────────────────────────────")
    t_nc, _, A_nc, _, _ = run_simulation(999)   # effectively no fogging
    auc_nc = np.trapezoid(A_nc, t_nc)
    print(f"  Peak adults  : {float(np.max(A_nc)):.1f}")
    print(f"  AUC          : {auc_nc:.1f} mosquito-days")
    print(f"  AUC reduction vs optimal ({optimal_ivl}d): "
          f"{(auc_nc - r_opt['auc']) / auc_nc * 100:.1f}%")
 
    print(f"\n{'='*72}")
    print(f"  RECOMMENDATION FOR BARANGAY IBA")
    print(f"{'='*72}")
    print(f"  A {optimal_ivl}-day fogging schedule is recommended for peak season.")
    print(f"  This keeps the adult population below the {threshold:.0f}-mosquito")
    print(f"  outbreak threshold while minimizing insecticide and fuel use.")
    print(f"  Total budget needed (60-day window): PHP {r_opt['op_cost']:,.0f}")
    print(f"{'='*72}\n")
 
 
# ═══════════════════════════════════════════════════════════════════════════════
# MAIN CODE
# ═══════════════════════════════════════════════════════════════════════════════
 
if __name__ == "__main__":
    results = run_sweep()
 
    # Determine optimal interval (lowest J score)
    optimal_ivl = min(results, key=lambda i: results[i]["J"])
 
    print_summary(results)
    sensitivity_analysis(optimal_ivl)