import sympy as sp
import numpy as ny
import scipy as sc
import matplotlib.pyplot as plt


def polynomial(a, x, n):
    r = 0.00

    for j in range (1, n+2):
        r += a[j-1]*x**(j-1)
        

    return r



N = int(input('Enter the degree of polynomial upto where you want to approximate: ')) 

x = sp.Symbol('x')  
a = [sp.Symbol(f'a{i}') for i in range(1, N+2)]  
poly = polynomial(a, x, N )
#print("P=", poly)


y=sp.Eq(poly.subs(x,0),1)


v=sp.solve(y,poly.subs(x,0))

poly=poly.subs(a[0],v[0])


poly_prime = sp.diff(poly,x)
#print(poly_prime)

res = poly_prime - poly

print('\n')
q=[]
for i in range(1,N+1):
    q.append(sp.integrate(x**(i) * res,(x,0,1)))
    #print(q[i-1])
    

num_solution = sp.solve(q, a)


updated_polynomial = poly.subs(num_solution)

print("The Polynomial obtained is :", updated_polynomial)

a = str(updated_polynomial)
a = '| ' + a + ' - e^x |'


def exp_function(x):
    return ny.exp(x)



poly_func = sp.lambdify(x, updated_polynomial, 'numpy')

def difference(x):
    return poly_func(x_values) - exp_function(x)

x_values = ny.linspace(0, 1, 10)
y_values = difference(x_values)
y_values = abs(y_values)


# Plotting
plt.figure(figsize=(8, 6))
plt.plot(x_values, y_values, label= a, color='r')
plt.title( 'Graph of the | y(calculated) - y(exact) | vs x :')
plt.xlabel('x')
plt.ylabel('| y(calculated) - y(exact) |')
plt.legend()
plt.grid(True)
plt.axhline(0, color='black',linewidth=0.5)
plt.axvline(0, color='black',linewidth=0.5)
plt.show()

 


