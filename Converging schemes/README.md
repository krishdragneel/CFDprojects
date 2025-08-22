
---

# Solving the Poisson Equation Using Iterative Numerical Methods 📐

This report details the numerical solution of a **two-dimensional Poisson differential equation** on a square domain using various **iterative methods**. The primary objective is to evaluate and compare the **performance and convergence behavior** of these methods under different **grid resolutions**.

Solutions are computed for two grid sizes: **41×41** and **81×81**, with a **convergence tolerance** set at:

10^{-6}

---

## ⚙️ Numerical Schemes Used

The following **five iterative schemes** are applied and compared:

### 1. **Jacobi Method**

* A simple, highly parallelizable method.
* Each new grid value is computed using values from the **previous iteration only**.
* **Slow convergence**, especially on finer grids.

### 2. **Gauss-Seidel Method**

* An enhancement of the Jacobi method.
* Uses the **most recently updated values** during the iteration.
* **Faster convergence** than Jacobi due to immediate data reuse.

### 3. **Successive Over-Relaxation (SOR)**

* A variation of Gauss-Seidel with a **relaxation factor** applied.
* When optimally tuned, it **accelerates convergence** significantly.
* Efficiency depends on selecting the right relaxation parameter.

### 4. **Red-Black Gauss-Seidel (RBGS)**

* A parallel-friendly version of Gauss-Seidel.
* Divides the grid into alternating "red" and "black" points.
* Solves all red points, then black points to avoid data dependency.
* Offers **good parallel performance** and **moderate-to-fast convergence**.

### 5. **Alternating Direction Implicit (ADI)**

* A more sophisticated method.
* Splits the problem by solving **one spatial direction at a time** implicitly.
* Typically **very fast convergence**, even on fine grids.

---

## 📊 Results and Convergence Analysis

* Results are visualized using **residual error plots** against the **number of iterations**, for both 41×41 and 81×81 grids.
* **3D plots** of the converged solutions are also provided to verify visual accuracy.

### 🔍 Observations:

* **ADI Method**

  * Consistently the **fastest** converging method.
  * Required **the fewest iterations** to meet the $10^{-6}$ convergence tolerance.

* **SOR Method**

  * Second-best performance.
  * Particularly efficient when a well-chosen relaxation factor is used.

* **RBGS Method**

  * Provided slightly better convergence rates than standard Gauss-Seidel.
  * Benefited from better parallel performance.

* **Gauss-Seidel Method**

  * Slower than SOR and RBGS but still faster than Jacobi.

* **Jacobi Method**

  * The **slowest** to converge.
  * Demonstrated the limitations of using outdated values during iteration.

Despite differences in convergence speed, the **final solutions across all methods** were visually and numerically **very close to the exact analytical solution**, confirming the **accuracy** of each method when run to convergence.

---

