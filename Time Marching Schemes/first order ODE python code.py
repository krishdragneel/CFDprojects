import numpy as np
import matplotlib.pyplot as plt

def explicitEuler( t , n , l , b ) :
    phi = [b]

    for i in range (1 , n ) :
        y = (1 + l*t)*phi[i-1]
        phi.append(y)
        #print(phi[i])

    return phi



def implicitEuler( t , n , l , b ) :
    phi = [b]

    for i in range (1 , n ) :
        y = phi[i-1]/(1 - l*t)
        phi.append(y)
        #print(phi[i])

    return phi

def crankNicolson( t , n , l , b ) :
    phi = [b]

    for i in range (1 , n ) :
        y = phi[i-1]*(1 + l*t*0.5)/(1 - l*t*0.5)
        phi.append(y)
       

    return phi

def rk2( t , n , l , b ) :
    phi = [b]

    for i in range(1, n):
        k1 = l * t * phi[i-1]
        k2 = l * t * (phi[i-1] + k1)
        y = phi[i-1] + 0.5 * k1 + 0.5 * k2
        phi.append(y)

    
    return phi

def rk4( t , n , l , b ) :
    phi = [b]

    for i in range(1, n):
        k1 = l * t * phi[i-1]
        k2 = l * t * (phi[i-1] + k1*0.5)
        k3 = l * t * (phi[i-1] + k2*0.5)
        k4 = l * t * (phi[i-1] + k3)
        y = phi[i-1] + (k1 + 2*k2 + 2*k3 + k4)/6
        phi.append(y)

    
    return phi


def rkw3( t , n , l , b ) :
    phi = [b]

    for i in range(1, n):
        k =  phi[i-1]
        k1 = l * k
        k+= t/3*k1
        k1= 5/9*k1+ l * k
        k+= 15/16*t*k1
        k1= -153/128*k1+ l*k
        k = k + 8/15*t*k1
        phi.append(k)
    
    return phi



numberOfIterations = int (input('Enter the number of iterations you want to compute : '))
eCoefficient = -1
initial_phi = 1
timeStep = float(input('Enter the time step : '))

x1= explicitEuler(timeStep, numberOfIterations+1 , eCoefficient , initial_phi )
x2= implicitEuler(timeStep, numberOfIterations+1 , eCoefficient , initial_phi )
x3= crankNicolson(timeStep, numberOfIterations+1 , eCoefficient , initial_phi )
x4= rk2(timeStep, numberOfIterations+1 , eCoefficient , initial_phi )
x5= rk4(timeStep, numberOfIterations+1 , eCoefficient , initial_phi )
x6= rkw3(timeStep, numberOfIterations+1 , eCoefficient , initial_phi )



def create_arithmetic_sequence(start, difference, length):
    return [start + i * difference for i in range(length)]

x_values = create_arithmetic_sequence( 0 , timeStep, numberOfIterations+1)

def exactSolution(x):
    return np.exp(x)

new_list = [-x for x in x_values]
x7= exactSolution(new_list)

plt.figure(figsize=(8, 6))
plt.plot(x_values, x1 , label= 'EE', color='r')
plt.plot(x_values, x2 , label= 'IE', color='b')
plt.plot(x_values, x3 , label= 'CN', color='g')
plt.plot(x_values, x4 , label= 'RK2', color='y')
plt.plot(x_values, x5 , label= 'RK4', color='m')
plt.plot(x_values, x6 , label= 'RKW3', color='c')
plt.plot(x_values, x7 , label= 'e^-x', color='k')

plt.title( 'Graph of the solution of dy/dt = -y for timestep = %f' %(timeStep) )
plt.xlabel('t')
plt.ylabel('y(t)')
plt.legend()
plt.grid(True)
plt.axhline(0, color='black',linewidth=0.5)
plt.axvline(0, color='black',linewidth=0.5)
plt.show()   

