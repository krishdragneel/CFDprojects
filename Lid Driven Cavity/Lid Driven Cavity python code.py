import numpy as np
import matplotlib.pyplot as plt


Re = 400.0                
#Re = float(input('Enter the Reynolds number:'))
#Nx = int(input('Enter the number of grids on a square domain of unit length '))
Nx=127
Ny = Nx           
dx, dy = 1.0 / (Nx + 1), 1.0 / (Ny + 1)  

dt = 0.0001                 
tolerance = 1e-2          


psi = np.zeros((Nx + 2, Ny + 2))  
omega = np.zeros((Nx + 2, Ny + 2))  


def solve_psi(psi, omega):
    psi_new = psi.copy()
    error = 1.0
    iteration = 0

    while error > tolerance and iteration < 100:
        error = 0.0
        for i in range(1, Nx + 1):
            for j in range(1, Ny + 1):
                psi_new[i, j] = 0.25 * (psi[i + 1, j] + psi[i - 1, j] + psi[i, j + 1] + psi[i, j - 1] + dx**2 * omega[i, j])
                error += ((psi_new[i, j] - psi[i, j]))**2
                
        psi[:] = psi_new[:]
        iteration += 1
        error = error / (Nx**2)
        error = np.sqrt(error)
    #print('Jacobi iterations of psi:', iteration)
    return psi_new


def apply_boundary_conditions_psi(psi, omega):
    psi[:, 0] = psi[:, 1]        
    psi[:, Ny + 1] = psi[:, Ny]  
    psi[0, :] = psi[1, :]        
    psi[Nx + 1, :] = dy + psi[Nx, :]  


def update_boundary_conditions_omega(psi, omega):
    omega[:, 0] = -16 * psi[:, 1] / dx**2  - omega[:,1]          
    omega[:, Ny + 1] = -16 * psi[:, Ny] / dx**2  - omega[:,Ny]     
    omega[0, :] = -16 * psi[1, :] / dy**2  - omega[1,:]          
    omega[Nx + 1, :] = -16 * psi[Nx, :] / dy**2 - 8 / dy - omega[Nx,:] 


def update_omega(psi, omega):
    omega_new = omega.copy()
    for i in range(1, Nx + 1):
        for j in range(1, Ny + 1):
            dpsi_dy = (psi[i+1, j] - psi[i-1, j]) / (2 * dy)
            dpsi_dx = (psi[i, j+1] - psi[i, j-1]) / (2 * dx)
            domega_dy = (omega[i+1, j] - omega[i-1, j]) / (2 * dy)
            domega_dx = (omega[i , j+1] - omega[i , j-1]) / (2 * dx)
            laplacian_omega = (omega[i + 1, j] - 2 * omega[i, j] + omega[i - 1, j]) / dy**2 + (omega[i, j + 1] - 2 * omega[i, j] + omega[i, j - 1]) / dx**2
            omega_new[i, j] = omega[i, j] + dt * (-dpsi_dy * domega_dx + dpsi_dx * domega_dy + laplacian_omega / Re)
    omega = omega_new.copy()
    return omega_new
    

apply_boundary_conditions_psi(psi, omega)

for step in range(100000):  
    print ('step of for:', step)
    psi = solve_psi(psi, omega)
    apply_boundary_conditions_psi(psi, omega) 
    omega = update_omega(psi, omega)
    update_boundary_conditions_omega(psi, omega)
    


u = np.zeros((Nx, Ny))
v = np.zeros((Nx, Ny))
    

for i in range(1, Nx):
    for j in range(1, Ny):
        u[i, j] = (psi[i+1, j] - psi[i-1, j]) / (2 * dy)  
        v[i, j] = -(psi[i, j+1] - psi[i, j-1]) / (2 * dx)  

u[0, :] = 0.0
u[:, 0] = 0.0
u[:, -1] = 0.0
u[-1, :] = 1
v[0, :] = 0.0
v[:, 0] = 0.0
v[:, -1] = 0.0
v[-1, :] = 0.0


X, Y = np.meshgrid(np.arange(1, Nx+1), np.arange(1, Ny+1))
plt.figure(figsize=(8, 8))
plt.streamplot(X, Y, u, v, color='b', linewidth=1, density=2)
plt.title(f'Velocity Field (u, v) at Re {Re}')
plt.xlabel('x')
plt.ylabel('y')
plt.show()
 
#-----------------------------------


x_index = int(0.5 * Nx)  
u_at_x_0_5 = u[:,x_index] 
y_values = np.arange(1, Ny + 1)
plt.figure(figsize=(8, 6))
plt.plot(y_values, u_at_x_0_5, label=r'$u$ at $x=0.5$', color='b')
plt.title('Velocity Component u vs y at x = 0.5')
plt.xlabel('y')
plt.ylabel('u')
plt.grid(True)
plt.legend()
plt.show()


#------------------------


y_index = int(0.5 * Nx)  
v_at_x_0_5 = v[x_index,:]  
x_values = np.arange(1, Ny + 1)
plt.figure(figsize=(8, 6))
plt.plot(x_values, v_at_x_0_5, label=r'$v$ at $y=0.5$', color='b')
plt.title('Velocity Component v vs x at y = 0.5')
plt.xlabel('y')
plt.ylabel('v')
plt.grid(True)
plt.legend()
plt.show()


