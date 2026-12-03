"""Measure the Polaris-K1 mount: its weight and balance point (center of mass),
with the mount sitting on top of the post (same position as build_stack.py)."""
import math
import gmsh

MM = 1e-3
INCH = 25.4 * MM
POST_L = 2.625 * INCH
RHO_STEEL = 8000          # density of stainless steel (kg per cubic meter)

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCScaling", MM)
occ = gmsh.model.occ

# Put the mount on top of the post, exactly like build_stack.py
mount = occ.importShapes("cad/POLARIS-K1-Step.step")
occ.translate(mount, -24.765 * MM, -0.635 * MM, -2.959 * MM)
occ.rotate(mount, 0, 0, 0, 0, 1, 0, math.pi / 2)
occ.translate(mount, 0, 0, POST_L)
occ.synchronize()

# Add up all 30 pieces
total_vol = 0
cx = cy = cz = 0
for dim, tag in mount:
    v = occ.getMass(dim, tag)                 # volume of this piece
    x, y, z = occ.getCenterOfMass(dim, tag)   # balance point of this piece
    total_vol += v
    cx += v * x; cy += v * y; cz += v * z
cx /= total_vol; cy /= total_vol; cz /= total_vol

print(f"Total volume : {total_vol / MM**3:.0f} mm^3")
print(f"Weight       : {total_vol * RHO_STEEL * 1000:.0f} g  (if it's all stainless steel)")
print(f"Balance point: x = {cx/MM:.2f} mm, y = {cy/MM:.2f} mm, z = {cz/MM:.2f} mm")
print(f"               (the top of the post is at z = {POST_L/MM:.2f} mm)")
gmsh.finalize()