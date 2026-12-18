from .inputs import Tres, phi, yg
from .pvt import Z, bg


def assembleIndependentVector(P_initial, P_guess):
    
    independent = np.zeros(numbeOfVertices)
    
    for region in grid.regions:
        k = propertyData.get(region.handle, "permeability")
    
        for element in region.elements:
            for vertex in element.vertices:
                
                P_inicial = P_initial[vertex.handle] #Pressão inicial do vértice
                P_chute = P_guess[vertex.handle] #Pressão depletada no vértice
                
                z_inicial = [Z(P,yg,Tres) for P in P_inicial]
                z_chute = [Z(P,yg,Tres) for P in P_chute]
                
                bg_inicial = [bg(P,z,Tres) for (P,z) in zip(P_inicial, z_inicial)]
                bg_chute = [bg(P,z,Tres) for (P,z) in zip(P_chute, z_chute)]
                
                chord_slope = [((phi/bg_chute[i]) - (phi/bg_inicial[i]))/(P_chute[i] - P_inicial[i]) for i in range(len(element.vertices))]
                
                #termo cumulativo
                independent[vertex.handle] += [(vertex.getSubElementVolume(element)*chord_slope[i]/timeStep) for i in range(len(element.vertices))]
                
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