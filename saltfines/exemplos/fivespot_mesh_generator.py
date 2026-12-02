import gmsh
import math

def generate_fivespot_mesh(L=1.0, rw=0.1, lc_well=0.01, lc_domain=0.05, output_msh="fivespot_param.msh"):
    """
    Generates a 2D mesh of a quarter five-spot and saves it in .msh format.
    
    Parameters:
    L         : Edge length of the square domain
    rw        : Radius of the injector and producer wells
    lc_well   : Characteristic element size (refinement) near the wells
    lc_domain : Characteristic mesh size in the rest of the domain
    """
    gmsh.initialize()
    
    if not output_msh.endswith(".msh"):
        output_msh += ".msh"
        
    gmsh.model.add("fivespot_param")

    # 1. Geometry construction via OpenCASCADE (OCC)
    # Main rectangle representing 1/4 of the five-spot pattern
    gmsh.model.occ.addRectangle(0, 0, 0, L, L, 1)
    
    # Disks for the wells (injector at the origin, producer at L,L)
    gmsh.model.occ.addDisk(0, 0, 0, rw, rw, 2)
    gmsh.model.occ.addDisk(L, L, 0, rw, rw, 3)

    # Boolean cut operation: Rectangle (1) MINUS Disks (2 and 3)
    gmsh.model.occ.cut([(2, 1)], [(2, 2), (2, 3)], 4)
    gmsh.model.occ.synchronize()

    # 2. Mapping of the geometric entities
    surfaces = gmsh.model.getEntities(2)
    curves = gmsh.model.getEntities(1)
    
    injector_tags = []
    producer_tags = []
    wall_tags = []

    # Identifies which boundary each curve belongs to from the position of its centre of mass
    for dim, tag in curves:
        x, y, _ = gmsh.model.occ.getCenterOfMass(dim, tag)
        
        dist_inj = math.hypot(x, y)
        dist_prod = math.hypot(x - L, y - L)
        
        # Tolerance margin (1.1) to ensure the arcs are identified correctly
        if dist_inj < rw * 1.1:
            injector_tags.append(tag)
        elif dist_prod < rw * 1.1:
            producer_tags.append(tag)
        else:
            wall_tags.append(tag)

    # 3. Definition of the Physical Groups (essential for the boundary markers in Firedrake)
    # Boundary IDs: 1=Injector, 2=Producer, 3=Closed walls
    gmsh.model.addPhysicalGroup(1, injector_tags, 1)
    gmsh.model.setPhysicalName(1, 1, "Injector")

    gmsh.model.addPhysicalGroup(1, producer_tags, 2)
    gmsh.model.setPhysicalName(1, 2, "Producer")

    gmsh.model.addPhysicalGroup(1, wall_tags, 3)
    gmsh.model.setPhysicalName(1, 3, "Walls")

    # Interior domain
    gmsh.model.addPhysicalGroup(2, [s[1] for s in surfaces], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")

    # 4. Mesh refinement (element size control)
    points = gmsh.model.getEntities(0)
    for dim, tag in points:
        x, y, _ = gmsh.model.occ.getCenterOfMass(dim, tag)
        dist_inj = math.hypot(x, y)
        dist_prod = math.hypot(x - L, y - L)
        
        # Applies a finer mesh (lc_well) at the well boundaries and a coarser one in the centre
        if dist_inj < rw * 1.5 or dist_prod < rw * 1.5:
            gmsh.model.mesh.setSize([(dim, tag)], lc_well)
        else:
            gmsh.model.mesh.setSize([(dim, tag)], lc_domain)

    # 5. Generation and export
    gmsh.model.mesh.generate(2)
    gmsh.write(output_msh)
    gmsh.finalize()
    
    return output_msh

if __name__ == "__main__":
    # Quick test if the script is run on its own
    generate_fivespot_mesh()
    print("Mesh generated successfully.")