import numpy as np
import matplotlib.pyplot as plt 


N = int(input('Enter the number of grids on a square domain of unit length ')) 
h = 1 / (N - 1)
tolerance=1e-6
jacobi_errors = []
gauss_errors = []
sor_errors = []
redBlack_errors = []
adi_errors = [] 
phi_jacobi = []
phi_gs = []
phi_sor = []
phi_rg = []
phi_adi = []


def S(x, y):
    z   =    (2 * np.sinh(10 * (x - 0.5)**2) +
            40 * (x - 0.5) * np.cosh(10 * (x - 0.5)**2) +
            100 * (y - 0.5)**2 * np.sinh(10 * (x - 0.5)**2) +
            2 * np.sinh(10 * (y - 0.5)**2) +
            40 * (y - 0.5) * np.cosh(10 * (y - 0.5)**2) +
            100 * (x - 0.5)**2 * np.sinh(10 * (y - 0.5)**2) +
            4 * (y - 0.5)**2 * np.exp(2 * x * y))
    return z


def analytical (x,y):
    t = ( x - 1/2 )**2 * np.sinh( 10 * (x -1/2)) + (y - 1/2)**2 * np.sinh(10 * (y - 1/2)) + np.exp( 2 * x * y)
    return t


def boundary_conditions(phi, N, h):
    for i in range(N):
        x = i * h
        phi[i, 0] = ( 0.25 * np.sinh(-5) + (x - 1/2)**2 * np.sinh(10 * (x - 1/2)) + 1 )
        phi[i, -1] = ( 0.25 * np.sinh(5) + (x - 1/2)**2 * np.sinh(10 * (x - 1/2)) + np.exp(2 * x) )
        phi[0, i] = ( 0.25 * np.sinh(-5) + (x - 1/2)**2 * np.sinh(10 * (x - 1/2)) + 1 )
        phi[-1, i] = ( 0.25 * np.sinh(5) + (x - 1/2)**2 * np.sinh(10 * (x - 1/2)) + np.exp(2 * x) )


def jacobi( N, h):
    phi = np.zeros((N, N))
    boundary_conditions(phi, N, h)
    phi_new1 = np.copy(phi)
    error = 1.0
    iteration = 0

    while error > tolerance :
        error = 0.0
        for i in range(1, N-1):
            for j in range(1, N-1):
                x = i * h
                y = j * h
                phi_new1[i, j] = 0.25 * (phi[i+1, j] + phi[i-1, j] + phi[i, j+1] + phi[i, j-1] - h**2 * S(x, y))
                error += abs(phi_new1[i, j] - phi[i, j])

        phi[:] = phi_new1[:]
        iteration += 1
        jacobi_errors.append(error)

    
    print(f"Jacobi method took {iteration} iterations to converge to a final residual error of {error}")
    return phi_new1

def gauss_seidel( N, h):
    phi = np.zeros((N, N))
    boundary_conditions(phi, N, h)
    phi_new2 = np.copy(phi)
    error = 1.0
    iteration = 0

    while error > tolerance :
        error = 0.0
        for i in range(1, N-1):
            for j in range(1, N-1):
                x = i * h
                y = j * h
                phi_new2[i, j] = 0.25 * (phi[i+1, j] + phi_new2[i-1, j] + phi[i, j+1] + phi_new2[i, j-1] - h**2 * S(x, y))
                error += abs(phi_new2[i, j] - phi[i, j])

        phi[:] = phi_new2[:]
        iteration += 1
        gauss_errors.append(error)

    
    print(f"Gauss-Seidal method took {iteration} iterationsto converge to a final residual error of {error}")
    return phi_new2

def sor( N, h):
    phi = np.zeros((N, N))
    boundary_conditions(phi, N, h)
    phi_new3 = np.copy(phi)
    error = 1.0
    iteration = 0
    lamda = 1.2

    while error > tolerance :
        error = 0.0
        for i in range(1, N-1):
            for j in range(1, N-1):
                x = i * h
                y = j * h
                q = phi[i][j]
                p = 0.25 * (phi[i+1, j] + phi_new3[i-1, j] + phi[i, j+1] + phi_new3[i, j-1] - h**2 * S(x, y))
                phi_new3[i, j] = (1 - lamda) * q + lamda * p
                error += abs(phi_new3[i, j] - phi[i, j])

        phi[:] = phi_new3[:]
        iteration += 1
        sor_errors.append(error)

    
    print(f"SOR method took {iteration} iterations to converge to a final residual error of {error}")
    return phi_new3
    
def redBlack( N, h):
    phi = np.zeros((N, N))
    boundary_conditions(phi, N, h)
    phi_new4 = np.copy(phi)
    error = 1.0
    iteration = 0

    while error > tolerance :
        error = 0.0
        for i in range(1, N-1):
            for j in range(1, N-1):
                if ( i + j) % 2 == 0 :
                    x = i * h
                    y = j * h
                    phi_new4[i, j] = 0.25 * (phi[i+1, j] + phi[i-1, j] + phi[i, j+1] + phi[i, j-1] - h**2 * S(x, y))
                    error += abs(phi_new4[i, j] - phi[i, j])

        phi[:] = phi_new4[:]

        for i in range(1, N-1):
            for j in range(1, N-1):
                if ( i + j) % 2 == 1 :
                    x = i * h
                    y = j * h 
                    phi_new4[i, j] = 0.25 * (phi[i+1, j] + phi[i-1, j] + phi[i, j+1] + phi[i, j-1] - h**2 * S(x, y))
                    error += abs(phi_new4[i, j] - phi[i, j])

        phi[:] = phi_new4[:]

        iteration += 1
        redBlack_errors.append(error)

    
    print(f"RedBlack Gauss Seidal method took {iteration} iterations to converge to a final residual error of {error}")
    return phi_new4

def tdma(a, b, c, d):
    
    N = len(d)
    c2 = np.zeros(N) 
    d2 = np.zeros(N) 
    X = np.zeros(N) 
    
    
    c2[0] = c[0]/b[0]  
    d2[0] = d[0]/b[0]
    
    for i in np.arange(1,N):
        denominator = b[i] - a[i]*c2[i-1]
        c2[i] = c[i]/denominator
        d2[i] = (d[i]-a[i]*d2[i-1])/denominator
    
    
    X[(N-1)] = d2[N-1]  

    for i in np.arange((N-2),-1,-1): 
        X[i] = (d2[i]) - (c2[i])*(X[i+1])
    
    return X

def adi( N, h):
    error = 1.0
    iteration = 0
    phi = np.zeros((N, N))
    boundary_conditions(phi, N, h)
    phi_new5 = np.copy(phi)
     

    while error > tolerance :
        error = 0.0
        phi_old = np.copy(phi)
        for j in range(1, N-1):
                q = j * h
                d = []
                a = np.full(N-2, 1)  
                b = np.full(N-2, -4)  
                c = np.full(N-2, 1)  
                
                for t in range (1,N-1):
                    r = t * h
                    d.append((h**2 * S(r,q) - (phi[t, j-1] + phi[t, j+1])))
                
                d[0] -= phi[0, j]
                d[-1] -= phi[-1,j]
                phi_new5[1:N-1, j] = tdma(a, b, c, d)
        
        phi[:] = phi_new5[:]
        

        for i in range(1, N-1):
            q = j * h
            a = np.full(N-2, 1)  
            b = np.full(N-2, -4)  
            c = np.full(N-2, 1)
            d = []
            
            for t in range (1,N-1):
                    r = t * h
                    d.append(h**2 * S(q,r) - (phi[i-1, t] + phi[i+1, t]))
            
            d[0] -= phi[i,0]
            d[-1] -= phi[i,-1]
            phi_new5[i, 1:N-1] = tdma(a, b, c, d)
            

        phi[:] = phi_new5[:]
        iteration += 1
        
        
        for i in range(1, N-1):
            for j in range(1, N-1):
                x = i * 1
                y = j * 1               
                error += abs(phi_new5[x,y] - phi_old[x,y])

        adi_errors.append(error)

    print(f"ADI method took {iteration} iterations to converge to a final residual error of {error}")
    return phi_new5



phi_jacobi = jacobi( N, h)
phi_gs = gauss_seidel( N, h)
phi_sor = sor( N,h)
phi_rg = redBlack( N, h )
phi_adi = adi(N, h)
#print(phi_jacobi)

iterations = np.arange(1, len(jacobi_errors) + 1)
iterations2 = np.arange(1, len(gauss_errors) + 1)
iterations3 = np.arange(1, len(sor_errors) + 1)
iterations4 = np.arange(1, len(redBlack_errors) + 1)
iterations5 = np.arange(1, len(adi_errors) + 1)
plt.plot(iterations, jacobi_errors, label='Jacobi', color='b')
plt.plot(iterations2, gauss_errors, label='Gauss_Seidal', color='r')
plt.plot(iterations3, sor_errors, label='SOR', color='g')
plt.plot(iterations4, redBlack_errors, label='RedBlack GS', color='y')
plt.plot(iterations5, adi_errors, label='ADI', color='m')
plt.xlabel('Number of Iterations')
plt.ylabel('Residual')
plt.title('Residual vs. Iterations in log vs log')
plt.yscale('log') 
plt.xscale('log')
plt.grid(True)
plt.legend()
#plt.show()

x_vals = np.linspace(0, 1, N)
y_vals = np.linspace(0, 1, N)
phi_analytical_vals = np.zeros((N, N))
for i in range(N):
    for j in range(N):
        phi_analytical_vals[i, j] = analytical(x_vals[i], y_vals[j])


fig = plt.figure(figsize=(15, 10))
X, Y = np.meshgrid(x_vals, y_vals)


ax1 = fig.add_subplot(231, projection='3d') 
ax1.plot_surface(X, Y, phi_analytical_vals, cmap='plasma')
ax1.set_title('Analytical Solution')
ax1.set_xlabel('x')
ax1.set_ylabel('y')


ax2 = fig.add_subplot(232, projection='3d')
ax2.plot_surface(X, Y, phi_jacobi, cmap='cividis')
ax2.set_title('Numerical Jacobi Solution')
ax2.set_xlabel('x')
ax2.set_ylabel('y')

ax5 = fig.add_subplot(233, projection='3d')
ax5.plot_surface(X, Y, phi_gs, cmap='viridis')
ax5.set_title('Numerical Gauss-Seidel Solution')
ax5.set_xlabel('x')
ax5.set_ylabel('y')


ax3 = fig.add_subplot(234, projection='3d')
ax3.plot_surface(X, Y, phi_sor, cmap='inferno')
ax3.set_title('Numerical SOR Solution ')
ax3.set_xlabel('x')
ax3.set_ylabel('y')


ax4 = fig.add_subplot(235, projection='3d')
ax4.plot_surface(X, Y, phi_rg, cmap='magma')
ax4.set_title('Numerical Red-Black GS Solution')
ax4.set_xlabel('x')
ax4.set_ylabel('y')


ax6 = fig.add_subplot(236, projection='3d')
ax6.plot_surface(X, Y, phi_adi, cmap='cividis')
ax6.set_title('Numerical ADI Solution')
ax6.set_xlabel('x')
ax6.set_ylabel('y')



plt.tight_layout()  
plt.show()