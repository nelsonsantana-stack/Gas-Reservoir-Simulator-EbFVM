import numpy as np
import gmsh

gmsh.initialize()
gmsh.model.add("reservatorio")
occ = gmsh.model.occ

xy = np.loadtxt("contornos.txt", skiprows=1)
pts = [occ.addPoint(x,y,0) for x,y in xy]

contorno = occ.addSpline(pts + [pts[0]])
occ.remove([(0,p) for p in pts[1:]])

laco = occ.addCurveLoop([contorno])
sup = occ.addPlaneSurface([laco])

occ.synchronize()
gmsh.fltk.run()

gmsh.finalize()