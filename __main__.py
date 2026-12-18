if __name__ == "__main__":
    
    problemData = PyEFVLib.ProblemData(
        meshFilePath = "mesh.msh",
        outputFilePath = "results/",
        numericalSettings = PyEFVLib.NumericalSettings(timeStep = 10,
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
)

