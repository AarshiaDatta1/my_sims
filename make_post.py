"""Draw the LIGO D1400377-2 post (0.75" dia x 2.625" tall) and save it as a CAD file."""
import gmsh

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)

d = 0.75 * 25.4     # post thickness: 0.75 inch  = 19.05 mm
L = 2.625 * 25.4    # post height:    2.625 inch = 66.675 mm

gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, L, d / 2)   # start at the floor, go straight up L
gmsh.model.occ.synchronize()

gmsh.write("cad/post.step")
gmsh.finalize()
print("Saved cad/post.step")
import subprocess
subprocess.run(["python", "view_post.py", "cad/post.step"])
subprocess.run(["explorer.exe", "post.png"])