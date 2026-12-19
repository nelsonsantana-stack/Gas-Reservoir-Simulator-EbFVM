import numpy as np

from inputs import Tres, phi, yg
from pvt import Z, bg


def assembleIndependentVector(P_initial, P_guess, problemData, timeStep):
    
    independent = np.zeros(numberOfVertices)
    
    for region in grid.regions:
        k = propertyData.get(region.handle, "permeability")
    
        for element in region.elements:
            for vertex in element.vertices:
                
                P_inicial = P_initial[vertex.handle] #Pressão inicial do vértice
                P_chute = P_guess[vertex.handle] #Pressão depletada no vértice
                
                z_inicial = Z(P_inicial,yg,Tres)
                z_chute = Z(P_chute,yg,Tres)
                
                bg_inicial = bg(P_inicial, z_inicial,Tres)
                bg_chute = bg(P_chute, z_chute,Tres)
                
                chord_slope = ((phi/bg_chute) - (phi/bg_inicial))/(P_chute - P_inicial)
                
                #termo cumulativo
                independent[vertex.handle] += (vertex.getSubElementVolume(element)*chord_slope/timeStep)*P_inicial
                
                #termo fonte/sumidouro
        
        # Neumann Boundary Condition
        for boundaryCondition in problemData.neumannBoundaries["temperature"]:
            for facet in boundaryCondition.boundary.facets:
                for outerFace in facet.outerFaces:
                    independent[outerFace.vertex.handle] += boundaryCondition.getValue(outerFace.vertex.handle, currentTime) * np.linalg.norm(outerFace.area.getCoordinates())
                        
        # Dirichlet Boundary Condition
        for boundaryCondition in problemData.dirichletBoundaries["temperature"]:
            for vertex in boundaryCondition.boundary.vertices:
                independent[vertex.handle] = boundaryCondition.getValue(vertex.handle, currentTime)
                    
    return independent