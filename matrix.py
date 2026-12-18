import numpy as np

from .inputs import Tres, phi, yg
from .pvt import Z, bg, ug


def assembleMatrix(P_initial, P_guess):
        
    matrix = np.zeros((numberOfVertices,numberOfVertices))
    
    def P_ip(P):
        
                        
        #Pontos do elemento isoparamétrico
        Pontos = [np.array([0,0]), np.array([1,0]), np.array([0,1])]
        
        #Pontos médios das faces do elemento isoparamétrico
        Pontos_médios = [(Pontos[i] + Pontos[(i+1) % 3]) / 2 for i in range(len(Pontos))]
        
        #Centróide do elemento isoparamétrico
        G = np.array([1/3, 1/3])
        
        #Coordenadas dos pontos de integração no plano isoparamétrico
        ips = [(Ponto_medio+G)/2 for Ponto_medio in Pontos_médios]
        
        #Funções de forma para um elemento isoparamétrico triangular
        def N1(ip):
            return 1 - ip[0] - ip[1]
        
        def N2(ip):
            return ip[0]
        
        def N3(ip):
            return ip[1]
        
        #Pressões nos pontos de integração
        return [N1(ips[i])*P[0] + N2(ips[i])*P[1] + N3(ips[i])*P[2] for i in range(3)] 
        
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
                
                #Termo acumulativo da diagonal da matriz
                matrix[vertex.handle][vertex.handle] += [(vertex.getSubElementVolume(element)*chord_slope[i]/timeStep) for i in range(len(element.vertices))]
                    
            for innerFace in element.innerFaces:
                area = innerFace.area.getCoordinates()[:dimension]
                
                backwardsVertexHandle, forwardVertexHandle = innerFace.getNeighborVerticesHandles()
                
                P_elemento = [P_guess[v.handle] for v in element.vertices]
                
                Pip = P_ip(P_elemento)
                 
                coefficients = -k * 1/( bg(Pip[innerFace.local], Z(Pip[innerFace.local], yg, Tres), Tres) * ug(Pip[innerFace.local], yg, Tres) ) * np.matmul(area.T, innerFace.globalDerivatives)
                for local, vertex in enumerate(element.vertices):
                    matrix[backwardsVertexHandle][vertex.handle] += coefficients[local]
                    matrix[forwardVertexHandle][vertex.handle] -= coefficients[local]
                            
    for boundaryCondition in problemData.dirichletBoundaries["pressure"]:
        for vertex in boundaryCondition.boundary.vertices:
            matrix[vertex.handle] = np.zeros(numberOfVertices)
            matrix[vertex.handle][vertex.handle] = 1.0
        
    return matrix                            
                