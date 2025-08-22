
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


nx = 100             
nt = 1000                      
re = 500
x_max = 1              
dx = 2 * x_max / (nx)    
dt = 0.001           
x = np.linspace(-x_max, x_max, nx)
alpha = 0.5 * dt / ( 2 * dx ) 
beta = dt / ( re * dx**2 )
results_explicit = []
results_implicit = []  


u1 = np.ones(nx)      
u1[int(nx/2 -1):] = 0 
u2 = u1.copy()   

def explicit_burgers(u):
    u_new = u.copy()
    results = [u.copy()] 
    #r1,r2 = [],[] 
    for t in range(nt):
        
        for i in range(1, nx - 1):
            
            u_new[i] = (u[i] -  dt / dx * (u[i + 1]**2 - u[i-1]**2) / 4 + dt / dx**2 * (u[i+1] - 2*u[i] + u[i-1]) / re)
            # if i == 359 :
            #     r1 = u_new.copy()
            # elif i == 419 :
            #     r2 = u_new.copy()
       
        u = u_new.copy()
        results.append(u.copy())
    
    return results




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



def implicit_burgers(u):
    
    u_new = u.copy()
    results2 = [u.copy()]  
   
    a = []
    b = []
    c = []
    d = []
    
    for t in range(nt):
        
        a = []
        b = []
        c = []
        d = []
        
        for i in range(1, nx - 1):             
         
            a.append( - ( alpha * u[i-1] + 0.5 * beta ) )
            b.append( 1 + beta )
            c.append( alpha * u[i+1] - 0.5 * beta )
            d.append( 0.5 * beta * u[i-1] + ( 1 - beta ) * u[i] + 0.5 * beta * u[i+1] ) 
        
        #print(len(tdma(a,b,c,d)))
        d[0] += ( alpha * u[0] + 0.5 * beta) * u[0]
        d[-1] -= ( alpha * u[-1] - 0.5 * beta) * u[-1]
        u_new[1:nx-1] = tdma(a,b,c,d)
        u = u_new.copy()
        results2.append(u.copy())
    
    return results2


def exact():
    
    x, xi, t, Re = sp.symbols('x xi t Re')


    G1 = xi + 0.5 * (x - xi)**2 / t 
    G =  0.5 * (x - xi)**2 / t


    numerator1 = ((x - xi) / t) * sp.exp(-0.5 * Re * G1)
    denominator1 = sp.exp(-0.5 * Re * G1)
    numerator = ((x - xi) / t) * sp.exp(-0.5 * Re * G)
    denominator = sp.exp(-0.5 * Re * G)

    t_val = float(input('Enter the time at which you want to get the curve of u_exact like at t = 0.47 :'))
    Re_val = float(input('Enter the Re at which you want to get the curve of u_exact like at Re = 10 :'))
    
    # t_val = 0.36
    # Re_val = 50


    numerator_integral = sp.integrate(numerator1.subs({t: t_val, Re: Re_val}), (xi, -sp.oo, 0)) + sp.integrate(numerator.subs({t: t_val, Re: Re_val}), (xi, 0, sp.oo))
    denominator_integral = sp.integrate(denominator1.subs({t: t_val, Re: Re_val}), (xi, -sp.oo, 0)) + sp.integrate(denominator.subs({t: t_val, Re: Re_val}), (xi, 0, sp.oo))


    u_expr = numerator_integral / denominator_integral


    u_func = sp.lambdify(x, u_expr, 'numpy')


    x_vals = np.linspace(-1, 1, 50)

    u_vals =[]

    for i in range (0, len(x_vals)):
        u_vals.append(u_func(x_vals[i]))

    plt.title(f"Plot for u_exact at t={t_val}, Re={Re_val}" )
    plt.plot(x_vals, u_vals, label=r'$\tilde{u}(x,t)$')
    plt.xlabel('x')
    plt.ylabel(r'$\tilde{u}$')
    #plt.title(r'Plot of $\tilde{u}(x)$')
    plt.legend()
    plt.grid(True)
    plt.show()


results_explicit = explicit_burgers(u1)
results_implicit = implicit_burgers(u2)

fig, ax = plt.subplots(figsize=(10, 10))
#line, = ax.plot(x, results_explicit[0])
line_explicit, = ax.plot(x, results_explicit[0], label='Explicit Method', color='blue')
line_implicit, = ax.plot(x, results_implicit[0], label='Implicit Method', color='red')


ax.set_xlim(-1, 1)
ax.set_ylim(-0.1, 2.1)
ax.set_title('Shock Propagation in Viscous Burgers Equation')
ax.set_xlabel('x')
ax.set_ylabel('u')
ax.grid(True)
ax.legend()

def animate(i):
    line_explicit.set_ydata(results_explicit[i])  
    line_implicit.set_ydata(results_implicit[i])  
    return line_explicit, line_implicit


anime = FuncAnimation(fig, animate, frames=len(results_implicit), interval=50, blit=True)


plt.show()

exact()

