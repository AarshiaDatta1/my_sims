"""Draw any CAD (STEP) file from 3 sides and save it as a picture.
Usage: python view_part.py cad/post.step   ->  saves post.png"""
import sys
import os
import gmsh
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.occ.importShapes(sys.argv[1])
gmsh.model.occ.synchronize()
x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(-1, -1)
gmsh.option.setNumber("Mesh.MeshSizeMax", max(x1 - x0, y1 - y0, z1 - z0) / 25)  # only for drawing
gmsh.model.mesh.generate(2)

# Collect the surface triangles
tris = []
for _, face in gmsh.model.getEntities(2):
    types, _, conn = gmsh.model.mesh.getElements(2, face)
    if len(types) == 0:
        continue
    ntags, xyz, _ = gmsh.model.mesh.getNodes(2, face, includeBoundary=True)
    where = {t: i for i, t in enumerate(ntags)}
    pts = xyz.reshape(-1, 3)
    tris += [pts[[where[n] for n in tri]] for tri in conn[0].reshape(-1, 3)]
gmsh.finalize()

# Same scale on all three axes, so the shape isn't stretched
center = np.array([(x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2])
half = max(x1 - x0, y1 - y0, z1 - z0) / 2 * 1.1

fig = plt.figure(figsize=(15, 5.5))
views = [(20, -55, "3D view"), (0, -90, "Side view (looking along y)"), (90, -90, "Top view (looking down)")]
for k, (elev, azim, title) in enumerate(views):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    ax.add_collection3d(Poly3DCollection(tris, facecolor="#9fb4d0", edgecolor="k", linewidth=0.1))
    ax.set_xlim(center[0] - half, center[0] + half)
    ax.set_ylim(center[1] - half, center[1] + half)
    ax.set_zlim(center[2] - half, center[2] + half)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev, azim)
    ax.set_title(title)
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
fig.suptitle(f"{sys.argv[1]}    size: {x1-x0:.2f} x {y1-y0:.2f} x {z1-z0:.2f}")
out = os.path.splitext(os.path.basename(sys.argv[1]))[0] + ".png"
plt.savefig(out, dpi=110)
print("Saved", out)