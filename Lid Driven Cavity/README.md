
---

# 🌀 2D Lid-Driven Cavity Simulation using Vorticity-Stream Function (Python)

This project is aPython simulation models the classic **2D lid-driven cavity problem** using the **vorticity–stream function formulation** of the incompressible Navier–Stokes equations. It solves for steady-state fluid flow in a square cavity where the **top lid moves**, driving circulation within the domain.

The governing equations are discretized on a uniform grid, and **iterative methods** are used to solve for the stream function and vorticity until the solution converges.

---

## ⚙️ Numerical Schemes Used

The simulation employs two main numerical techniques:

### 1. **Jacobi Iteration for Stream Function ($\psi$)**

* Implemented in the `solve_psi` function.
* Solves the **Poisson equation** for the stream function.
* Uses a **Jacobi iterative scheme**, updating each grid point using values from the previous iteration.
* Iterates until either:

  * The **residual falls below a specified tolerance**, or
  * The **maximum number of iterations is reached**.

### 2. **Explicit Time Stepping for Vorticity ($\omega$)**

* Implemented in the `update_omega` function.
* Solves the **unsteady vorticity transport equation** using an **explicit time-marching scheme**.
* Requires a **small time step (`dt`)** for numerical stability.

---

## 🔄 The Simulation Algorithm

The overall algorithm follows a **coupled, iterative loop**:

1. Solve for the **stream function ($\psi$)** using the current vorticity field ($\omega$).
2. Apply the **boundary conditions** for $\psi$.
3. Update the **vorticity field ($\omega$)** using the newly computed $\psi$.
4. Apply the **boundary conditions** for $\omega$.
5. Repeat steps 1–4 for a specified number of iterations (e.g., **100,000 steps**) to reach steady state.

---

## 📊 Post-Processing and Visualization

After convergence:

* The **velocity components** $u$ and $v$ are computed from the stream function.
* A **streamplot** visualizes the flow field within the cavity.
* Additional plots display:

  * Horizontal velocity along the **vertical centerline**, and
  * Vertical velocity along the **horizontal centerline**,

  providing detailed insights into flow structure and boundary layer development.

---

