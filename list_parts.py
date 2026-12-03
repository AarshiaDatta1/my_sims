"""List every solid piece in a CAD (STEP) file with its size and volume."""
import sys
import gmsh

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.occ.importShapes(sys.argv[1])
gmsh.model.occ.synchronize()

for dim, tag in gmsh.model.getEntities(3):
    x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(dim, tag)
    vol = gmsh.model.occ.getMass(dim, tag)          # volume of this piece
    print(f"piece {tag:2d}: {x1-x0:6.2f} x {y1-y0:6.2f} x {z1-z0:6.2f} mm   volume {vol:9.1f} mm^3")

gmsh.finalize()