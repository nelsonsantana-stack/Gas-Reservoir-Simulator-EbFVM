import numpy as np

import PyEFVLib

from .indepentVector import assembleIndependentVector
from .matrix import assembleMatrix

problemData = PyEFVLib.ProblemData(
        meshFilePath = "mesh.msh",
        outputFilePath = "results/",
        numericalSettings = PyEFVLib.NumericalSettings(timeStep = 10),
        propertyData = PyEFVLib.PropertyData({
            "Body": {
                "permeability": 10.0 #mD
            },
        }),
        boundaryConditions = PyEFVLib.BoundaryConditions({
            "pressure": {
                "InitialValue": 4015 #Psia
            }
        }),
                                                       
    )

propertyData = problemData.propertyData
timeStep = problemData.timeStep
grid = problemData.grid
numberOfVertices = problemData.grid.numberOfVertices
dimension = problemData.grid.dimension

saver = PyEFVLib.MeshioSaver(grid, problemData.outputFilePath, problemData.libraryPath, extension="xdmf")

pressureField = np.repeat(0.0, numberOfVertices)
oldPressureField = problemData.initialValues["pressure"].copy()

steadyStateCriterion = problemData.tolerance
difference = 2*steadyStateCriterion
stepInTime = 0
currentTime = 0
convergedToSteadyState = False

while not convergedToSteadyState:
    
    initialPressureField = oldPressureField.copy()
    pressureFieldGuess = initialPressureField - 1
    cont = 0
    
    while True:
        
        #Criando matrix Ax = B
        independent = assembleIndependentVector(initialPressureField, pressureFieldGuess) #add pressure field and pressure field guess to independent vector
        matrix = assembleMatrix(initialPressureField, pressureFieldGuess) #add pressure field guess as input to assemble matrix function
        
        depletedPressureField = np.linalg.solve(matrix, independent)
        
        tol = np.abs((depletedPressureField - initialPressureField)/initialPressureField)
        
        pressureFieldGuess = depletedPressureField
        
        if np.all(tol <= 1e-6):
            initialPressureField = depletedPressureField
            pressureFieldGuess = initialPressureField - 1
            break
        if cont >= 50:
            print('Max iteration for Pressure distribution convergence acchieved. Pressure distribution has not converged!')
            initialPressureField = depletedPressureField
            pressureFieldGuess = initialPressureField - 1
            break
        
        #contador de iterações para convergencia
        cont += 1
        
    
    difference = max( abs(pressureField - oldPressureField) )
    
    oldPressureField = pressureField.copy()
    currentTime += timeStep
    stepInTime += 1
    
    saver.save("pressureField", pressureField, currentTime)
    print(f"{stepInTime:>9}        {currentTime:>14.2e}     {timeStep:>14.2e}     {difference:>14.2e}")
        
    convergedToSteadyState = ( difference <= steadyStateCriterion ) or ( currentTime >= problemData.finalTime ) or ( stepInTime >= problemData.maxNumberOfIterations )
            
saver.finalize()