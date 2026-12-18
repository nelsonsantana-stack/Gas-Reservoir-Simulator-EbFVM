import math

import numpy as np


def Z(P,yg,T): #Hall-Yarborough Gas Compressibility factor 
    
    cont = 0
    
    ppc = 677 + 15*yg - 37.5*(yg**2)
    tpc = 168 + 325*yg -12.5*(yg**2)
    tpr = ((T+460)/tpc)**-1 #Temperatura em rankine, com input T em fanhrenheit
    ppr = P/ppc

    yk = 0.0125*ppr*tpr*(math.exp(-1.2*((1-tpr)**2)))

    x1 = -0.06125*ppr*tpr*(math.exp(-1.2*((1-tpr)**2)))
    x2 = (14.76*tpr - 9.76*(tpr**2) + 4.58*(tpr**3))
    x3 = (90.7*tpr - 242.2*(tpr**2) + 42.4*(tpr**3))
    x4 = (2.18 + 2.82*tpr)

    Fy = x1 + ((yk + (yk**2) + (yk**3) + (yk**4))/((1 - yk)**3)) - x2*(yk**2) + x3*(yk**x4)

    Fy1 = ((1 + 4*yk + 4*(yk**2) - 4*(yk**3) + (yk**4))/((1-yk)**4)) - 2*(x2)*yk + x3*x4*(yk**(x4-1))

    yk1 = yk - Fy/Fy1

    e = (yk1 - yk)/yk1

    E = abs(e)

    while E > 10e-12:

        Fy = x1 + ((yk + (yk**2) + (yk**3) + (yk**4))/((1 - yk)**3)) - x2*(yk**2) + x3*(yk**x4)
        
        Fy1 = ((1 + 4*yk + 4*(yk**2) - 4*(yk**3) + (yk**4))/((1-yk)**4)) - 2*(x2)*yk + x3*x4*(yk**(x4-1))

        yk1 = yk - Fy/Fy1

        e = (yk1 - yk)/yk1
        
        yk = yk1

        E = abs(e)
        
        cont += 1
        
        if cont >= 50:
            print('Max iteration for Z calculation has been achieved. Z has not converged !')
            break
            
    
    return (0.06125*ppr*tpr/yk1)*math.exp(-1.2*((1-tpr)**2))

def bg(P,Z,T): #Gas FVF, cuft/scf
    
    return 0.005035*(T+460)*Z/P #Input temperature in fahrenheit

def ug(P,yg,T): #Carr-Kobayashi-Burrows gas viscosity
    
    u1 = (1.709*(1e-5 - 2.062*1e-6*yg))*(T) + (8.118*1e-3) - (6.15*1e-3*np.log10(yg)) #Temperature is in fahrenheit
    
    ppc = 677 + 15*yg - 37.5*(yg**2)
    tpc = 168 + 325*yg -12.5*(yg**2)
    Tpr = ((T+460)/tpc) #temperature input is in fahrenheit, final temperature is in Rankine
    Ppr = P/ppc
    
    a = [
        -2.46211820,
         2.970547414,
        -2.86264054e-1,
         8.05420522e-3,
         2.80860949,
        -3.49803305,
         3.60373020e-1,
        -1.04432400e-2,
        -7.93385648e-1,
         1.39643306,
        -1.49144925e-1,
         4.41015512e-3,
         8.39387178e-2,
        -1.86408848e-1,
         2.03367881e-2,
        -6.09579263e-4
    ]

    F = (
        a[0] + a[1]*Ppr + a[2]*Ppr**2 + a[3]*Ppr**3
        + Tpr*(a[4] + a[5]*Ppr + a[6]*Ppr**2 + a[7]*Ppr**3)
        + Tpr**2*(a[8] + a[9]*Ppr + a[10]*Ppr**2 + a[11]*Ppr**3)
        + Tpr**3*(a[12] + a[13]*Ppr + a[14]*Ppr**2 + a[15]*Ppr**3)
    )
    
    return (u1 / Tpr) * np.exp(F)
