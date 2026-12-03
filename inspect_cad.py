"""Open a CAD (STEP) file and print how each parts' size."""
import sys
import gmsh

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)

gmsh.model.occ.importShapes(sys.argv[1])    # load the CAD file
gmsh.model.occ.synchronize()

solids = gmsh.model.getEntities(3)          # the 3D solid pieces in the file
print("Solid pieces in file:", len(solids))

xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(-1, -1)
print(f"Size: {xmax-xmin:.2f} x {ymax-ymin:.2f} x {zmax-zmin:.2f}")

gmsh.finalize()