"""Show every piece of a CAD file, one small picture per piece:
the piece in red, the rest faint gray, with its number and size
(the same numbers list_parts.py prints). Saves parts_labeled.png."""
import sys
import math
import gmsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.occ.importShapes(sys.argv[1])
gmsh.model.occ.synchronize()
gmsh.option.setNumber("Mesh.MeshSizeMax", 2.5)      # mm; only for drawing
gmsh.model.mesh.generate(2)

# Collect the triangles of each piece
pieces = []
for dim, tag in gmsh.model.getEntities(3):
    tris = []
    for _, face in gmsh.model.getBoundary([(dim, tag)], oriented=False):
        types, _, conn = gmsh.model.mesh.getElements(2, face)
        if len(types) == 0:
            continue
        ntags, xyz, _ = gmsh.model.mesh.getNodes(2, face, includeBoundary=True)
        where = {t: i for i, t in enumerate(ntags)}
        pts = xyz.reshape(-1, 3)
        tris += [pts[[where[n] for n in tri]] for tri in conn[0].reshape(-1, 3)]
    x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(dim, tag)
    size = f"{x1-x0:.2f} x {y1-y0:.2f} x {z1-z0:.2f} mm"
    pieces.append((tag, tris, size))
gmsh.finalize()

all_tris = [t for _, tris, _ in pieces for t in tris]

# One small picture per piece
ncol = 6
nrow = math.ceil(len(pieces) / ncol)
fig = plt.figure(figsize=(3.2 * ncol, 3.4 * nrow))
for i, (tag, tris, size) in enumerate(pieces):
    ax = fig.add_subplot(nrow, ncol, i + 1, projection="3d")
    ax.add_collection3d(Poly3DCollection(all_tris, facecolor="0.8", edgecolor="none", alpha=0.08))
    ax.add_collection3d(Poly3DCollection(tris, facecolor="red", edgecolor="none", alpha=0.9))
    ax.set_xlim(-28, 28); ax.set_ylim(-28, 28); ax.set_zlim(-28, 28)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(25, -60)
    ax.set_axis_off()
    ax.set_title(f"piece {tag}\n{size}", fontsize=10)
plt.tight_layout()
plt.savefig("parts_labeled.png", dpi=90)
print("Saved parts_labeled.png")