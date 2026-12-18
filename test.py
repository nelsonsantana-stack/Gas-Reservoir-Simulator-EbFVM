import PyEFVLib
import numpy as np

def simulate_reservoir(problemData):
    
    propertyData = problemData.propertyData
    timeStep = problemData.timeStep
    grid = problemData.grid
    numberOfVertices = problemData.grid.numberOfVertices
    dimension = problemData.grid.dimension
    
    saver = PyEFVLib.MeshioSaver(grid, problemData.outputFilePath, problemData.libraryPath, extension="xdmf")
    
    pressureField = np.repeat(0.0, numberOfVertices)
    oldPressureField = problemData.initialValues["pressure"].copy()
    
    
    
    