
---

# Solving an ODE using the Finite Element Method (FEM) 📊

This project demonstrates the application of the **Finite Element Method (FEM)** to solve the ordinary differential equation (ODE):


{dy}/{dx} - y = 0


over the domain 0 < x < 1, with the boundary condition:

y(0) = 1

The **exact solution** to this ODE is:

y = e^x

The core of this work involves using a **polynomial approximation** for the solution $y$, and applying the **Galerkin method** to satisfy the governing equation in a **weighted-residual sense**. The accuracy of the FEM solution is evaluated by varying the number of basis functions $N$ from 1 to 5.

---

## 🧠 Methodology

The approximate solution is assumed to be a polynomial of the form:

y(x) = 1 + summation[a_j * x^j] (j: 1 to N)

The **residue** $R$ is defined as the error when the approximate solution is substituted into the original ODE:

R = {dy}/{dx} - y


To minimize this error, the **weighted residual integral** is set to zero:

integral[ R * w_m * dx] = 0 from 0 to 1


The **weight functions** $w_m$ are chosen from the same basis set as the trial functions. In this project:

w_m = x^m

This results in a **system of linear equations** for the unknown coefficients $a_1, a_2, ..., a_N$, which are then solved numerically.

---

## 📊 Results

The FEM solution was computed for:

N = 1, 2, 3, 4, 5

For each case, the polynomial approximation of $y(x)$ was obtained. A key observation is that **as N increases, the FEM solution converges to the exact solution** y = e^x, with decreasing error.

### 📉 Error Analysis

The absolute error:

| y_{{calculated}} - y_{{exact}}|


was plotted for each value of $N$. The plots clearly show that **error decreases as N increases**, indicating the **convergence of the FEM solution** toward the analytical solution.

---

## ✅ Conclusion

* The **Galerkin-based FEM** approach provides increasingly accurate approximations of the ODE solution as the number of basis functions increases.
* This project highlights how **numerical methods can effectively solve simple ODEs** and approximate analytical solutions with arbitrary accuracy, depending on the order of the approximation.

---


