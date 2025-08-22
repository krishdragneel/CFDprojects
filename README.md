---

# 🔬 Computational Physics Projects Summary

---

## 📊 Project 1: FEM for Solving an ODE

This project applied the **Finite Element Method (FEM)** to solve a first-order ordinary differential equation with a given boundary condition. The solution was approximated using a **polynomial expansion** and a **Galerkin weighted-residual approach**.

* The number of basis functions (N) was varied from 1 to 5.
* As N increased, the polynomial approximation improved significantly, and the error between the FEM solution and the exact solution decreased.
* The report included polynomial expressions for each N and visualized the error reduction across the domain.

---

## 📉 Project 2: Numerical Solutions for ODEs

This project explored **numerical techniques** for solving both first-order and second-order ordinary differential equations.

### 🔹 First-Order ODE

* The equation was solved using methods including **Explicit Euler**, **Implicit Euler**, **Crank-Nicolson**, and **Runge-Kutta** variants (RK2, RK4, RKW3).
* For small time steps, all methods performed well.
* For larger time steps, **Implicit Euler** and **Crank-Nicolson** maintained numerical stability, while **Explicit Euler** became unstable.

### 🔹 Second-Order ODE

* A harmonic oscillator equation was transformed into a system of first-order equations and solved numerically.
* Methods compared included **Explicit Euler**, **Implicit Euler**, **Crank-Nicolson**, and **Runge-Kutta**.
* The **Explicit Euler** method diverged at larger time steps, while others like **Crank-Nicolson** and **RK4** closely matched the expected oscillatory behavior.

---

## 💻 Project 3: Poisson Equation with CFD

This project numerically solved the **Poisson equation** on a square domain using multiple iterative solvers, with comparisons made for **41×41** and **81×81** grids.

* The iterative schemes used were: **Jacobi**, **Gauss-Seidel**, **Successive Over-Relaxation (SOR)**, **Red-Black Gauss-Seidel (RBGS)**, and **Alternating Direction Implicit (ADI)**.
* The **ADI method** converged the fastest, followed by **SOR**, **RBGS**, **Gauss-Seidel**, and lastly **Jacobi**.
* 3D plots of the final solutions showed that all methods produced results close to the analytical solution.

---

## 🌊 Project 4: 1D Viscous Burgers' Equation

This project simulated shock wave propagation in a one-dimensional flow using the **viscous Burgers' equation**.

* Solutions were computed using **explicit** and **implicit** numerical schemes.
* Two **Reynolds numbers** (Re = 10 and Re = 50) were analyzed at different time steps.
* At lower Reynolds numbers, both methods matched the analytical solution well.
* At higher Reynolds numbers, the explicit scheme developed disturbances, while the **implicit scheme** remained stable and accurate.

---

## 🌀 Project 5: Lid-Driven Cavity Simulation

This project implemented a **2D lid-driven cavity simulation** using **Python** and the **vorticity–stream function** formulation.

* The stream function was solved using **Jacobi iteration**.
* The vorticity was updated using an **explicit time-stepping scheme**.
* The simulation iterated over many time steps to reach steady-state behavior.
* The results were visualized using **streamline plots** and **velocity profiles** along the cavity centerlines, revealing the classic vortex structures driven by the moving lid.

---

Let me know if you'd like this exported into a `.txt` or `.md` file!
