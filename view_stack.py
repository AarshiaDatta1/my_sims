"""Draw a picture of the stack (base + post + mount) and save it as stack.png."""
import math
import gmsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

MM = 1e-3
INCH = 25.4 * MM
POST_D = 0.75 * INCH
POST_L = 2.625 * INCH

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCScaling", MM)
occ = gmsh.model.occ

# Same placement as build_stack.py (not glued: only for the picture)
base = occ.importShapes("cad/BA2-Step.step")
occ.translate(base, 49.06 * MM, -12.05084 * MM, -0.57 * MM)
occ.rotate(base, 0, 0, 0, 1, 0, 0, math.pi / 2)
post = [(3, occ.addCylinder(0, 0, 0, 0, 0, POST_L, POST_D / 2))]
mount = occ.importShapes("cad/POLARIS-K1-Step.step")
occ.translate(mount, -24.765 * MM, -0.635 * MM, -2.959 * MM)
occ.rotate(mount, 0, 0, 0, 0, 1, 0, math.pi / 2)
occ.translate(mount, 0, 0, POST_L)
occ.synchronize()

# Cover the outside surfaces with triangles (only for drawing)
gmsh.option.setNumber("Mesh.MeshSizeMax", 3 * MM)
gmsh.model.mesh.generate(2)

def triangles(parts):
    out = []
    for dimtag in parts:
        for _, face in gmsh.model.getBoundary([dimtag], oriented=False):
            types, _, conn = gmsh.model.mesh.getElements(2, face)
            if len(types) == 0:
                continue
            tags, xyz, _ = gmsh.model.mesh.getNodes(2, face, includeBoundary=True)
            where = {t: i for i, t in enumerate(tags)}
            pts = xyz.reshape(-1, 3) * 1000          # meters -> mm for the plot
            for tri in conn[0].reshape(-1, 3):
                out.append(pts[[where[n] for n in tri]])
    return out

colors = {"BA2 base": "#7a9cc6", "post": "#9a9a9a", "Polaris mount": "#d4a35f"}
tris = {"BA2 base": triangles(base), "post": triangles(post), "Polaris mount": triangles(mount)}
gmsh.finalize()

fig = plt.figure(figsize=(14, 6))
views = [(20, -55, "3D view"), (0, -90, "Side view"), (0, 0, "Front view (looking at the mirror)")]
for k, (elev, azim, title) in enumerate(views):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    for name, t in tris.items():
        ax.add_collection3d(Poly3DCollection(t, facecolor=colors[name], edgecolor="k", linewidth=0.05))
    ax.set_xlim(-55, 55); ax.set_ylim(-55, 55); ax.set_zlim(-10, 120)
    ax.set_box_aspect((110, 110, 130))
    ax.view_init(elev, azim)
    ax.set_title(title)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)"); ax.set_zlabel("z = up (mm)")
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in colors.values()],
           labels=list(colors), loc="lower center", ncol=3)
plt.savefig("stack.png", dpi=120)
print("Saved stack.png")